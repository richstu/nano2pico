#!/usr/bin/env python3
"""@package docstring
Generates MC photon efficiencies
"""

from argparse import ArgumentParser
from array import array
from correctionlib import schemav2 
from math import sqrt, hypot
import json
import ROOT
import glob
import os

#constants
ETA_BINS = [-2.0,-1.566,-1.444,-0.8,0.0,0.8,1.444,1.566,2.0]
PT_BINS = [10.0,20.0,35.0,50.0,100.0,200.0,500.0]

#ROOT JIT'ed C++ definitions
ROOT.gInterpreter.Declare('''
template <class C>
using RVec = ROOT::VecOps::RVec<C>;
using std::vector;

float dr(float eta1, float phi1, float eta2, float phi2) {
  float dphi = fmod(fabs(phi2-phi1), 2.0*M_PI);
  if (dphi > M_PI) {
    dphi = 2.0*M_PI-dphi;
  }
  return sqrt((eta2-eta1)*(eta2-eta1)+dphi*dphi);
}

RVec<bool> get_ph_sig_wp90(RVec<float>& ph_pt, RVec<bool>& ph_isEB, RVec<bool>& ph_isEE, RVec<bool>& ph_id90, RVec<bool>& ph_elveto, RVec<float>& ph_drmin,
                           RVec<int>& ph_elidx, RVec<bool>& el_sig) {

  RVec<bool> is_sig(ph_pt.size(), false);

  for (unsigned iph = 0; iph < ph_pt.size(); iph++) {
    if (ph_pt[iph] < 15.0f) continue;
    if (!(ph_isEB[iph] || ph_isEE[iph])) continue;
    if (!ph_id90[iph]) continue;
    if (!ph_elveto[iph]) continue;
    if (!(ph_drmin[iph] > 0.3f)) continue;

    // Exact match to PhotonProducer::IsSignal index check
    int el_idx = ph_elidx[iph];
    if (!(el_idx == -1 || !el_sig[el_idx])) continue;

    is_sig[iph] = true;
  }
  return is_sig;
}


RVec<bool> found_ph(RVec<bool> ph_sig, RVec<float> ph_eta, 
                    RVec<float> ph_phi, RVec<float> ph_drmin, RVec<int> ph_pflavor, 
                    RVec<float> mc_eta, RVec<float> mc_phi) {
  RVec<bool> found_photon(mc_eta.size(), false);
  for (unsigned imc = 0; imc < mc_eta.size(); imc++) {
    for (unsigned iph = 0; iph < ph_sig.size(); iph++) {
      if (!ph_sig[iph]) continue;
      if (ph_drmin[iph] < 0.3) continue;
      if (ph_pflavor[iph] != 1) continue;
      if (dr(ph_eta[iph], ph_phi[iph], mc_eta[imc], mc_phi[imc])<0.2) {
        found_photon[imc] = true;
        break;
      }
    }
  }
  return found_photon;
}

//checks there is a separation of at least 0.3 from the nearest (prompt) lepton
RVec<bool> mc_leptonsep(RVec<float> mc_eta, RVec<float> mc_phi, RVec<int> mc_id,
                        RVec<int> mc_statusflag) {
  RVec<bool> no_nearby_lepton(mc_eta.size(),true);
  for (unsigned imc = 0; imc < mc_eta.size(); imc++) {
    bool nolepton = true;
    for (unsigned imc2 = 0; imc2 < mc_eta.size(); imc2++) {
      if ((mc_statusflag[imc2]&0x1)!=0&&(mc_statusflag[imc2]&0x1000)!=0) {
        if (abs(mc_id[imc2])==11 || abs(mc_id[imc2])==13) {
          if (dr(mc_eta[imc], mc_phi[imc], mc_eta[imc2], mc_phi[imc2]) < 0.3) {
            no_nearby_lepton[imc] = false;
          }
        }
      }
    }
  }
  return no_nearby_lepton;
}

''')

def sanitize_nodes(node):
  if isinstance(node, dict):
    for key, value in node.items():
      if key == 'edges' and isinstance(value, list) and len(value) > 0:
        if isinstance(value[0], list):
          node[key] = [[float(x) for x in sublist] for sublist in value]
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
    corr.append(json.loads(json_text))
  json_dict = {
    'schema_version' : 2,
    'description' : '',
    'corrections' : corr
  }
  return json.dumps(json_dict,indent=2)

def generate_mchists(pico_filename):
  '''Generate MC efficiency ratio plot

  pico_filename     filename of HH(bbyy) pico(s) for appropriate era
  '''
  #get MC efficiencies from picos
  df = ROOT.RDataFrame('tree',pico_filename)
  #is prompt, stable, and first copy photon not near lepton
  selection_str = ('(mc_id==22)&&((mc_statusflag&0x1)!=0)'
                  +'&&((mc_statusflag&0x1000)!=0)'
                  +'&&(mc_status==1)&&(mc_lepveto)')
  df = df.Define('ph_sig_wp90','get_ph_sig_wp90(photon_pt,photon_isScEtaEB,photon_isScEtaEE,photon_id,photon_elveto,photon_drmin,photon_elidx,el_sig)')
  df = df.Define('mc_phreco',
                 'found_ph(ph_sig_wp90,photon_eta,photon_phi,photon_drmin,photon_pflavor,mc_eta,mc_phi)')
  df = df.Define('mc_lepveto',
                 'mc_leptonsep(mc_eta,mc_phi,mc_id,mc_statusflag)')
  df = df.Define('mcph_pt','mc_pt['+selection_str+']')
  df = df.Define('mcph_eta','mc_eta['+selection_str+']')
  df = df.Define('mcph_reco','mc_phreco['+selection_str+']')
  df = df.Define('mcmatchph_pt','mcph_pt[mcph_reco]')
  df = df.Define('mcmatchph_eta','mcph_eta[mcph_reco]')
  den_hist_ptr = df.Histo2D(('den_hist','den_hist',len(ETA_BINS)-1,
                            array('d',ETA_BINS),len(PT_BINS)-1,
                            array('d',PT_BINS)),'mcph_eta','mcph_pt','w_lumi')
  num_hist_ptr = df.Histo2D(('num_hist','num_hist',len(ETA_BINS)-1,
                            array('d',ETA_BINS),len(PT_BINS)-1,
                            array('d',PT_BINS)),'mcmatchph_eta','mcmatchph_pt',
                            'w_lumi')
  print('Processing HH(bbyy) samples, this may take some time.')
  ratio_hist = num_hist_ptr.GetPtr()
  den_hist = den_hist_ptr.GetPtr()
  ratio_hist.Divide(den_hist)
  return ratio_hist

def make_correction(name, values):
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
          edges=[PT_BINS,ETA_BINS],
          content=values,
          flow='clamp',
          ),
      )

def generate_correctionlib(pico_filename, out_filename):
  '''Generate correctionlib file with muon scale factors

  pico_filename  filename of HH(bbyy) pico(s) for appropriate era
  out_filename   output filename
  '''

  #get inputs
  mceff_hist = generate_mchists(pico_filename)

  #calculate effs and generate output
  eff_mc = []
  unc_mc = []
  for ipt in range(len(PT_BINS)-1):
    for ieta in range(len(ETA_BINS)-1):
      eff_mc.append(mceff_hist.GetBinContent(ieta+1,ipt+1))
      unc_mc.append(mceff_hist.GetBinError(ieta+1,ipt+1))

  json_eff_mc = make_correction('effmc',eff_mc)
  json_unc_mc = make_correction('systmc',unc_mc)

  with open(out_filename,'w') as out_file:
    out_file.write(fix_correctionlib_json([
        json_eff_mc.json(exclude_unset=True),
        json_unc_mc.json(exclude_unset=True),
        ]))

if __name__ == '__main__':
  parser = ArgumentParser(prog='process_photonmceff',
                          description='Generates photon correctionlib files')
  parser.add_argument('-y','--year', default='2016')
  parser.add_argument('-f','--pico_filename', nargs='+', required=True)
  parser.add_argument('-o','--output_filename', required=True)
  args  = parser.parse_args()

  ROOT.EnableImplicitMT()
  # Expand any quoted wildcards or directories into a flat list of ROOT files
  input_files = []
  for pattern in args.pico_filename:
    matched = glob.glob(pattern)
    if matched:
      input_files.extend(matched)
    else:
      # Keep XRootD paths (root://...) or literal paths untouched
      input_files.append(pattern)


  generate_correctionlib(input_files, args.output_filename)
#  generate_correctionlib(args.input_filename, args.output_filename)
