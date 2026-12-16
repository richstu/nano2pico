#!/usr/bin/env python3
"""@package docstring
Generates our format muon weights from ttbar
"""

from argparse import ArgumentParser
from array import array
import correctionlib
from correctionlib import schemav2 
from math import sqrt, hypot
import json
import ROOT
import glob
import os

#constants
#ETA_BINS = [-2.4, -2.1, -1.6, -1.2, -0.9, -0.6, -0.3, -0.2, 0.2, 0.3, 0.6, 0.9, 1.2, 1.6, 2.1, 2.4]
#PT_BINS = [5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 50.0, 60.0, 80.0, 200.0]
#PT_BINS_2022 = [5.0, 12.0, 17.0, 22.0, 27.0, 32.0, 40.0, 50.0, 60.0, 80.0, 200.0]

ETA_BINS = [-2.4, -2.1, -1.6, -1.2, -0.9, -0.3, -0.2, 0.2, 0.3, 0.6, 0.9, 1.2, 1.6, 2.1, 2.4]
PT_BINS = [15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 120.0]


#ROOT JIT'ed C++ definitions
ROOT.gInterpreter.Declare('''
template <class C>
using RVec = ROOT::VecOps::RVec<C>;
using std::vector;

float dr(float eta1, float phi1, float eta2, float phi2) {
  float dphi = fmod(fabs(phi2-phi1), 2.0*M_PI);
  if (dphi > M_PI) {
    dphi = 2*M_PI-dphi;
  }
  return sqrt((eta2-eta1)*(eta2-eta1)+dphi*dphi);
}

RVec<bool> get_mu_veto(RVec<float>& mu_pt, RVec<float>& mu_eta, RVec<float>& mu_dz, RVec<float>& mu_dxy, RVec<float>& mu_miniso, RVec<bool> mu_mediumid) {
  RVec<bool> mu_veto(mu_pt.size(), false);
  for (unsigned imu = 0; imu < mu_pt.size(); imu++) {
    if (mu_pt[imu] <= 10.0f || fabs(mu_eta[imu]) >= 2.4f) continue;
    if (!mu_mediumid[imu]) continue;
    if (fabs(mu_dz[imu])>0.5f) continue;
    if (fabs(mu_dxy[imu])>0.2f) continue;
    if (mu_miniso[imu] >= 0.2f) continue;

    mu_veto[imu] = true;
  }
  return mu_veto;
}


RVec<bool> mc_muonreco(RVec<bool> mu_veto, RVec<float> mu_eta, 
                         RVec<float> mu_phi, RVec<float> mc_eta, 
                         RVec<float> mc_phi) {
  vector<bool> found_muon(mc_eta.size(),false);
  for (unsigned imc = 0; imc < mc_eta.size(); imc++) {
    bool match = false;
    for (unsigned imu = 0; imu < mu_veto.size(); imu++) {
      if (mu_veto[imu]) {
        if (dr(mu_eta[imu], mu_phi[imu], mc_eta[imc], mc_phi[imc])<0.4) {
          found_muon[imc] = true;
        }
      }
    }
  }
  return found_muon;
}

''')

def sanitize_nodes(node):
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "edges" and isinstance(value, list):
                if len(value) > 0:
                    # Check if it is a 2D list (multibinning)
                    if isinstance(value[0], list):
                        node[key] = [[float(x) for x in sublist] for sublist in value]
                    # Otherwise, it is a 1D flat list (standard binning)
                    else:
                        node[key] = [float(x) for x in value]
            else:
                sanitize_nodes(value)
    elif isinstance(node, list):
        for item in node:
            sanitize_nodes(item)


def fix_correctionlib_json(json_texts):
  '''Fixes the format of correctionlib json created using corr.json, since
  it is not properly formatted by default
  '''
  corr = []
  for json_text in json_texts:
    parsed = json.loads(json_text)
    sanitize_nodes(parsed)
    corr.append(parsed)
  json_dict = {
    'schema_version' : 2,
    'description' : '',
    'corrections' : corr
  }
  return json.dumps(json_dict,indent=2)

def generate_mchists(pico_filename,pt_bins):
  '''Generate MC efficiency ratio plot

  pico_filename     filename of ttbar pico(s) for appropriate era
  pt_bins           list of bin boundaries (floats)
  '''
  #get MC efficiencies from picos
  df = ROOT.RDataFrame('tree',pico_filename)
  df.Filter('stitch')
  #is prompt and is last copy
  status_str = '(abs(mc_id)==13)&&((mc_statusflag&0x1)!=0)&&((mc_statusflag&0x2000)!=0)'
  df = df.Define('mu_veto','get_mu_veto(mu_pt,mu_eta,mu_dz,mu_dxy,mu_miniso,mu_mediumid)')
  df = df.Define('mc_mureco','mc_muonreco(mu_veto,mu_eta,mu_phi,mc_eta,mc_phi)')
  df = df.Define('mcmu_pt','mc_pt['+status_str+']')
  df = df.Define('mcmu_eta','mc_eta[' + status_str+']')
  df = df.Define('mcmu_reco','mc_mureco[' +status_str+']')
  df = df.Define('mcmatchmu_pt','mcmu_pt[mcmu_reco]')
  df = df.Define('mcmatchmu_eta','mcmu_eta[mcmu_reco]')
  den_hist_ptr = df.Histo2D(('den_hist','den_hist',len(ETA_BINS)-1,
                            array('d',ETA_BINS),len(pt_bins)-1,
                            array('d',pt_bins)),'mcmu_eta','mcmu_pt','w_lumi')
  num_hist_ptr = df.Histo2D(('num_hist','num_hist',len(ETA_BINS)-1,
                            array('d',ETA_BINS),len(pt_bins)-1,
                            array('d',pt_bins)),'mcmatchmu_eta','mcmatchmu_pt',
                            'w_lumi')
  print('Processing DY samples, this may take some time.')
  ratio_hist = num_hist_ptr.GetPtr()
  den_hist = den_hist_ptr.GetPtr()
  ratio_hist.Divide(den_hist)
  return ratio_hist

def make_correction(name, values, pt_bins):
  '''Generates correctionlib corrections with given name and values
  '''
  return schemav2.Correction(
      name=name,
      version=1,
      inputs=[schemav2.Variable(name='pt', type='real', description='Muon pt'),
              schemav2.Variable(name='eta', type='real', description='Muon eta')],
      output=schemav2.Variable(name='sf', type='real', description=name),
      data=schemav2.MultiBinning(
          nodetype='multibinning',
          inputs=['pt','eta'],
          edges=[pt_bins,ETA_BINS],
          content=values,
          flow='clamp',
          ),
      )

def generate_correctionlib(pico_filename, out_filename, year, map_id_, map_iso_=None):
  '''Generate correctionlib file with muon scale factors

  hzzroot_filename  filename of ttbar derived SFs
  pico_filename     filename of ttbar pico(s) for appropriate era
  '''
  mceff_hist = generate_mchists(pico_filename,PT_BINS)

  #calculate SFs and uncertainties
  pass_sf = []
  pass_unc = []
  fail_sf = []
  fail_unc = []
  for ipt in range(len(PT_BINS)-1):
    for ieta in range(len(ETA_BINS)-1):
      #eta = min(abs(ETA_BINS[ieta]), 2.3999)
      #pt = PT_BINS[ipt] #min(abs(PT_BINS[ipt]), 119.9999)
      eta = min(abs(0.5 * (ETA_BINS[ieta] + ETA_BINS[ieta + 1])), 2.3999)
      pt = min(0.5 * (PT_BINS[ipt] + PT_BINS[ipt + 1]), 119.9999)
      id_nom = map_id_.evaluate(eta, pt, "nominal")
      id_syst = map_id_.evaluate(eta, pt, "syst")
      id_stat = map_id_.evaluate(eta, pt, "stat")
      id_unc = hypot(id_syst,id_stat)
      total_sf = id_nom
      total_unc = id_unc
      if (year=="2022" or year=="2022EE" or year=="2023" or year == "2023BPix" or year=="2024" or year=="2025"):
          iso_nom = map_iso_.evaluate(eta, pt, "nominal")
          iso_syst = map_iso_.evaluate(eta, pt, "syst")
          iso_stat = map_iso_.evaluate(eta, pt, "stat")
          iso_unc = hypot(iso_syst,iso_stat)
          total_sf = id_nom*iso_nom
          total_unc = total_sf* hypot(id_unc/id_nom, iso_unc/iso_nom)
 
      pass_sf.append(total_sf)
      pass_unc.append(total_unc)
   
      mc_eff = min(max(mceff_hist.GetBinContent(ieta + 1, ipt + 1), 0.0), 0.999)
      mc_unc = mceff_hist.GetBinError(ieta + 1, ipt + 1)

      if mc_eff < 0.999:
        data_eff = mc_eff * total_sf
        w_fail = (1.0 - data_eff) / (1.0 - mc_eff)

        # Exact error propagation for w_fail = (1 - SF * eps) / (1 - eps)
        d_sf = (mc_eff / (1.0 - mc_eff)) * total_unc
        d_mc = (abs(1.0 - total_sf) / ((1.0 - mc_eff) ** 2)) * mc_unc
        w_fail_unc = hypot(d_sf, d_mc)
      else:
        w_fail = 1.0
        w_fail_unc = 0.0

      fail_sf.append(w_fail)
      fail_unc.append(w_fail_unc)

  #generate output
  json_pass_sf = make_correction('sf_pass',pass_sf,PT_BINS)
  json_pass_unc = make_correction('unc_pass',pass_unc,PT_BINS)
  json_fail_sf = make_correction('sf_fail',fail_sf,PT_BINS)
  json_fail_unc = make_correction('unc_fail',fail_unc,PT_BINS)

  with open(out_filename,'w') as out_file:
    out_file.write(fix_correctionlib_json([
        json_pass_sf.json(exclude_unset=True),
        json_pass_unc.json(exclude_unset=True),
        json_fail_sf.json(exclude_unset=True),
        json_fail_unc.json(exclude_unset=True)
        ]))


if __name__ == '__main__':
  parser = ArgumentParser(prog='process_muonweights',
                          description='Generates muon correctionlib files')
  parser.add_argument('-y','--year',default='2016')
  parser.add_argument('-f','--pico_filename', nargs='+')
  parser.add_argument('-o','--output_filename')
  args  = parser.parse_args()

  # Expand any quoted wildcards or directories into a flat list of ROOT files
  input_files = []
  for pattern in args.pico_filename:
    matched = glob.glob(pattern)
    if matched:
      input_files.extend(matched)
    else:
      # Keep XRootD paths (root://...) or literal paths untouched
      input_files.append(pattern)

  year = args.year

  #get inputs
  json_file = "/net/cms37/data2/mlai/nano2pico_higgsino_2026/data/higgsino/"+args.year+"/muon_Z.json"
  with open(json_file, "r", encoding="utf-8") as f:
      data = json.load(f)
  sanitize_nodes(data)
  json_string = json.dumps(data)
  cset = correctionlib.CorrectionSet.from_string(json_string)
  if (year=="2016" or year=="2016APV" or year=="2017" or year=="2018"):
      map_id_ = cset["NUM_MediumID_DEN_genTracks"]

  if (year=="2022" or year=="2022EE" or year=="2023" or year=="2023BPix" or year=="2024" or year=="2025"):
      map_id_ = cset["NUM_MediumID_DEN_TrackerMuons"]
      map_iso_ = cset["NUM_MediumMiniIso_DEN_MediumID"]

  ROOT.EnableImplicitMT()

  if (year=="2022" or year=="2022EE" or year=="2023" or year=="2023BPix" or year=="2024" or year=="2025"):
      generate_correctionlib(input_files, args.output_filename, year, map_id_, map_iso_,)
  else:
      generate_correctionlib(input_files ,args.output_filename, year, map_id_)

#  generate_correctionlib(map_id_, map_iso_, args.dypico_filename, 
#                        args.output_filename, args.year)

