#!/usr/bin/env python3
"""@package docstring
Generates our format muon weights from H->ZZ
"""

from argparse import ArgumentParser
from array import array
import correctionlib
from correctionlib import schemav2 
from math import sqrt, hypot
import json
import ROOT
import glob 

#constants
#ETA_BINS = [-2.4, -2.1, -1.6, -1.2, -0.9, -0.6, -0.3, -0.2, 0.2, 0.3, 0.6, 0.9, 1.2, 1.6, 2.1, 2.4]
#PT_BINS = [5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 50.0, 60.0, 80.0, 200.0]
#PT_BINS_2022 = [5.0, 12.0, 17.0, 22.0, 27.0, 32.0, 40.0, 50.0, 60.0, 80.0, 200.0]

ETA_BINS = [-2.0, -1.566, -1.4442, -0.8, 0.0, 0.8, 1.4442, 1.566, 2.0]
PT_BINS = [10.0,20.0,30.0,35.0,45.0,50.0,75.0,100.0,500.0]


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

RVec<bool> mc_electronreco(RVec<bool> el_sig, RVec<float> el_eta, 
                         RVec<float> el_phi, RVec<float> mc_eta, 
                         RVec<float> mc_phi) {
  vector<bool> found_el(mc_eta.size(),false);

  for (unsigned imc = 0; imc < mc_eta.size(); imc++) {
    bool match = false;
    for (unsigned iel = 0; iel < el_sig.size(); iel++) {
      if (el_sig[iel]) {
        if (dr(el_eta[iel], el_phi[iel], mc_eta[imc], mc_phi[imc])<0.4) {
          match = true;
          break;
        }
      }
    }
    found_el[imc] = match;
  }
  return found_el;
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
  #is prompt and is first copy
  df.Filter('stitch')
  status_str = '(abs(mc_id)==11)&&((mc_statusflag&0x1)!=0)&&((mc_statusflag&0x2000)!=0)'
  df = df.Define('mc_elreco','mc_electronreco(el_sig,el_eta,el_phi,mc_eta,mc_phi)')
  df = df.Define('mcel_pt','mc_pt['+status_str+']')
  df = df.Define('mcel_eta','mc_eta[' + status_str+']')
  df = df.Define('mcel_reco','mc_elreco[' +status_str+']')
  df = df.Define('mcmatchel_pt','mcel_pt[mcel_reco]')
  df = df.Define('mcmatchel_eta','mcel_eta[mcel_reco]')
  den_hist_ptr = df.Histo2D(('den_hist','den_hist',len(ETA_BINS)-1,
                            array('d',ETA_BINS),len(pt_bins)-1,
                            array('d',pt_bins)),'mcel_eta','mcel_pt','w_lumi')
  num_hist_ptr = df.Histo2D(('num_hist','num_hist',len(ETA_BINS)-1,
                            array('d',ETA_BINS),len(pt_bins)-1,
                            array('d',pt_bins)),'mcmatchel_eta','mcmatchel_pt',
                            'w_lumi')
  print('Processing tt samples, this may take some time.')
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
      inputs=[schemav2.Variable(name='pt', type='real', description='Electron pt'),
              schemav2.Variable(name='eta', type='real', description='Electron eta')],
      output=schemav2.Variable(name='sf', type='real', description=name),
      data=schemav2.MultiBinning(
          nodetype='multibinning',
          inputs=['pt','eta'],
          edges=[pt_bins,ETA_BINS],
          content=values,
          flow='clamp',
          ),
      )

def get_reco_wp(year, pt):
  """Returns the exact CMS EGM Reco WorkingPoint key for a given era and pT."""
  # Run 2 (UL): split at 20 GeV
  if year in ["2016APV", "2016", "2017", "2018"]:
    if pt < 20.0:
      return "RecoBelow20"
    else:
      return "RecoAbove20"

  # Run 3 (2022/2023+): split at 20 GeV and 75 GeV
  else:
    if pt < 20.0:
      return "RecoBelow20"
    elif pt < 75.0:
      return "Reco20to75"
    else:
      return "RecoAbove75"

def generate_correctionlib(map_id_, pico_filename, out_filename, year):
  '''Generate correctionlib file with electron scale factors

  pico_filename     filename of Z->mumu pico(s) for appropriate era
  '''
  mceff_hist = generate_mchists(pico_filename,PT_BINS)

  if (year=="2016"):
      year_string = "2016postVFP"
  elif (year=="2016APV"):
      year_string = "2016preVFP"
  elif (year=="2017"):
      year_string = "2017"
  elif (year=="2018"):
      year_string = "2018"
  elif (year=="2022"):
      year_string = "2022Re-recoBCD"
  elif (year=="2022EE"):
      year_string = "2022Re-recoE+PromptFG"
  elif (year=="2023"):
      year_string = "2023PromptC"
  elif (year=="2023BPix"):
      year_string = "2023PromptD"
  elif (year=="2024"):
      year_string = "2024Prompt"
  elif (year=="2025"):
      year_string = "2025Prompt"
  elif (year=="2026"):
      year_string = "2026Prompt"
  else:
      year_string = "2023PromptD"
      print("Invalid yaer. Default to 2023BPix")

  #calculate SFs and uncertainties
  pass_sf = []
  pass_unc = []
  fail_sf = []
  fail_unc = []
  pass_sfup = []
  pass_sfdown = []
  fail_sfup = []
  fail_sfdown = []

  for ipt in range(len(PT_BINS)-1):
    pt = min(0.5 * (PT_BINS[ipt] + PT_BINS[ipt + 1]), 499.9999)
    reco_wp = get_reco_wp(year, pt)

    for ieta in range(len(ETA_BINS)-1):
      eta = 0.5 * (ETA_BINS[ieta] + ETA_BINS[ieta + 1])

      if (year=="2023" or year=="2023BPix"):
        sf_nom_id = map_id_.evaluate(year_string, "sf", "Medium", eta, pt, -1.0)
        sf_up_id = map_id_.evaluate(year_string, "sfup", "Medium", eta, pt, -1.0)
        sf_down_id = map_id_.evaluate(year_string, "sfdown", "Medium", eta, pt, -1.0)

        sf_nom_reco = map_id_.evaluate(year_string, "sf", reco_wp, eta, pt, -1.0)
        sf_up_reco = map_id_.evaluate(year_string, "sfup", reco_wp, eta, pt, -1.0)
        sf_down_reco = map_id_.evaluate(year_string, "sfdown", reco_wp, eta, pt, -1.0)

      else:
        sf_nom_id = map_id_.evaluate(year_string, "sf", "Medium", eta, pt)
        sf_up_id = map_id_.evaluate(year_string, "sfup", "Medium", eta, pt)
        sf_down_id = map_id_.evaluate(year_string, "sfdown", "Medium", eta, pt)

        sf_nom_reco = map_id_.evaluate(year_string, "sf", reco_wp, eta, pt)
        sf_up_reco = map_id_.evaluate(year_string, "sfup", reco_wp, eta, pt)
        sf_down_reco = map_id_.evaluate(year_string, "sfdown", reco_wp, eta, pt)

      sf_nom = sf_nom_id * sf_nom_reco
      sf_up = sf_up_id * sf_up_reco
      sf_down = sf_down_id * sf_down_reco
      
      pass_sf.append(sf_nom)
      pass_sfup.append(sf_up)
      pass_sfdown.append(sf_down)
      mc_eff = mceff_hist.GetBinContent(ieta+1,ipt+1)
      mc_unc = mceff_hist.GetBinError(ieta+1,ipt+1)

      mc_up = min(1,mc_eff+mc_unc)
      mc_down = max(0,mc_eff-mc_unc)

      data_eff = mc_eff*pass_sf[-1]
      data_up = mc_up*pass_sfup[-1]
      data_down = mc_down*pass_sfdown[-1]

      fail_sf.append(1.0)
      fail_sfup.append(1.0)
      fail_sfdown.append(1.0)
      if (mc_eff < 1.0):
          fail_sf[-1] = (1.0-data_eff)/(1.0-mc_eff)
          fail_sfup[-1] = (1.0-data_down)/(1.0-mc_up)
          fail_sfdown[-1] = (1.0-data_up)/(1.0-mc_down)

      print(pt, eta, data_eff, mc_eff)


  #generate output
  json_pass_sf = make_correction('sf_pass',pass_sf,PT_BINS)
  json_pass_sfup = make_correction('sfup_pass',pass_sfup,PT_BINS)
  json_pass_sfdown = make_correction('sfdown_pass',pass_sfdown,PT_BINS)
  json_fail_sf = make_correction('sf_fail',fail_sf,PT_BINS)
  json_fail_sfup = make_correction('sfup_fail',fail_sfup,PT_BINS)
  json_fail_sfdown = make_correction('sfdown_fail',fail_sfdown,PT_BINS)

  with open(out_filename,'w') as out_file:
    out_file.write(fix_correctionlib_json([
        json_pass_sf.json(exclude_unset=True),
        json_pass_sfup.json(exclude_unset=True),
        json_pass_sfdown.json(exclude_unset=True),
        json_fail_sf.json(exclude_unset=True),
        json_fail_sfup.json(exclude_unset=True),
        json_fail_sfdown.json(exclude_unset=True)
        ]))

if __name__ == '__main__':
  parser = ArgumentParser(prog='process_electronweights',
                          description='Generates electron correctionlib files')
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

  #get inputs
  json_file = "/net/cms37/data2/mlai/nano2pico_higgsino_2026/data/higgsino/"+args.year+"/electron.json"
  with open(json_file, "r", encoding="utf-8") as f:
      data = json.load(f)
  sanitize_nodes(data)
  json_string = json.dumps(data)
  cset = correctionlib.CorrectionSet.from_string(json_string)
  
  year = args.year
  if ("201" in year):
      map_id_ = cset["UL-Electron-ID-SF"]
  else:
      map_id_ = cset["Electron-ID-SF"] # ID and reco SF (reco for run 3 only)

  ROOT.EnableImplicitMT()

  generate_correctionlib(map_id_, input_files, args.output_filename, args.year)
