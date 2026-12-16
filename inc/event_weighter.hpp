#ifndef H_EVENT_WEIGHTER
#define H_EVENT_WEIGHTER

#include <string>
#include <memory>
#include <vector>
#include <utility>

#include "TH2D.h"
#include "TH2F.h"

#include "correction.h"
#include "zgbkg_isr_weighter.hpp"
#include "photon_shape_weighter.hpp"
#include "pico_tree.hpp"

//b-tagging algorithm used for scale factors, working points, and MC
//efficiencies. Run 2 uses DeepJet (DeepFlavour), 2022-2023 use ParticleNet,
//2024 onward use UParT. Only these sets exist in the respective btagging.json
//files, so the choice is not free.
enum class BTagAlgo { deepflav, pnetb, uptb };

//maps a year string ("2016APV", "2022EE", "2024", ...) onto the tagger used
//for that year. Shared by process_nano (to pick working points) and
//EventWeighter (to pick correction sets and pico branches) so the two cannot
//drift apart.
BTagAlgo GetBTagAlgo(const std::string &year);

class EventWeighter{
public:
  EventWeighter(std::string year, const std::vector<float> &btag_wpts);

  void ElectronSF(pico_tree &pico);

  void ElectronVetoSF(pico_tree &pico);

  void ElectronMinisoSF(pico_tree &pico);

  void PhotonSF(pico_tree &pico, bool apply_fail_sf = true);

  void MuonSF(pico_tree &pico);
  
  void MuonVetoSF(pico_tree & pico);

  void MuonMinisoSF(pico_tree &pico);

  void PileupSF(pico_tree &pico);

  void bTaggingSF(pico_tree &pico);

  void jetpuIdSF(pico_tree &pico, float min_jet_pt = 0.f);

  void PhotonShapeSF(pico_tree &pico);

  void FakePhotonSF(pico_tree &pico);

  void ZISRSF(pico_tree &pico);

  void NNLOCorrection(pico_tree &pico);

private:
  std::string in_file_electron_;
  std::string in_file_electron_veto_;
  std::string in_file_photon_;
  std::string in_file_photon_low_;
  std::string in_file_photon_mceff_;
  std::string in_file_muon_;
  std::string in_file_muon_veto_;
  std::string in_file_pu_;
  std::string in_file_btag_;
  std::string in_file_btag_mceff_;
  std::string in_file_jetpuid_;
  std::string in_file_electron_iso0p10_;
  std::string in_file_electron_iso0p15_;
  std::string in_file_electron_reco_;
  std::string in_file_muon_iso0p10_;
  std::string in_file_muon_iso0p15_;
  std::string in_file_ggf_nnlo_;
  std::string key_;
  std::string puName_;
  std::string year_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_veto_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_reco_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_bpixhole_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_veto_bpixhole_;
  std::unique_ptr<correction::CorrectionSet> cs_photon_;
  std::unique_ptr<correction::CorrectionSet> cs_photon_low_;
  std::unique_ptr<correction::CorrectionSet> cs_photon_mceff_;
  std::unique_ptr<correction::CorrectionSet> cs_muon_;
  std::unique_ptr<correction::CorrectionSet> cs_muon_veto_;
  std::unique_ptr<correction::CorrectionSet> cs_pileup_;
  std::unique_ptr<correction::CorrectionSet> cs_btag_;
  std::unique_ptr<correction::CorrectionSet> cs_btag_mceff_;
  std::unique_ptr<correction::CorrectionSet> cs_jetpuid_;
  std::unique_ptr<correction::CorrectionSet> cs_el_iso0p10_;
  std::unique_ptr<correction::CorrectionSet> cs_el_iso0p15_;
  std::unique_ptr<correction::CorrectionSet> cs_el_hole_iso0p10_;
  std::unique_ptr<correction::CorrectionSet> cs_el_hole_iso0p15_;
  std::unique_ptr<correction::CorrectionSet> cs_mu_iso0p10_;
  std::unique_ptr<correction::CorrectionSet> cs_mu_iso0p15_;
  std::unique_ptr<correction::CorrectionSet> cs_fakephoton_;
  std::unique_ptr<correction::CorrectionSet> cs_ggf_nnlo_;
  correction::Correction::Ref map_photon_id_;
  correction::Correction::Ref map_photon_csev_;
  correction::Correction::Ref map_photon_pixveto_; // S2
  correction::Correction::Ref map_photon_mceff_;
  correction::Correction::Ref map_photon_mcunc_;
  correction::Correction::Ref map_photon_id_low_pass_;
  correction::Correction::Ref map_photon_id_low_pass_unc_;
  correction::Correction::Ref map_electron_id_pass_;
  correction::Correction::Ref map_electron_id_pass_up_;
  correction::Correction::Ref map_electron_id_pass_dn_;
  correction::Correction::Ref map_electron_id_fail_;
  correction::Correction::Ref map_electron_id_fail_up_;
  correction::Correction::Ref map_electron_id_fail_dn_;
  correction::Correction::Ref map_electron_hole_id_pass_;
  correction::Correction::Ref map_electron_hole_id_pass_up_;
  correction::Correction::Ref map_electron_hole_id_pass_dn_;
  correction::Correction::Ref map_electron_hole_id_fail_;
  correction::Correction::Ref map_electron_hole_id_fail_up_;
  correction::Correction::Ref map_electron_hole_id_fail_dn_;
  correction::Correction::Ref map_electron_veto_hole_id_pass_;
  correction::Correction::Ref map_electron_veto_hole_id_pass_up_;
  correction::Correction::Ref map_electron_veto_hole_id_pass_dn_;
  correction::Correction::Ref map_electron_veto_hole_id_fail_;
  correction::Correction::Ref map_electron_veto_hole_id_fail_up_;
  correction::Correction::Ref map_electron_veto_hole_id_fail_dn_;
  correction::Correction::Ref map_electron_reco_pass_;
  correction::Correction::Ref map_electron_reco_pass_unc_;
  correction::Correction::Ref map_electron_reco_fail_;
  correction::Correction::Ref map_electron_reco_fail_unc_;
  correction::Correction::Ref map_electron_veto_pass_;
  correction::Correction::Ref map_electron_veto_pass_up_;
  correction::Correction::Ref map_electron_veto_pass_dn_;
  correction::Correction::Ref map_electron_veto_fail_;
  correction::Correction::Ref map_electron_veto_fail_up_;
  correction::Correction::Ref map_electron_veto_fail_dn_;
  correction::Correction::Ref map_muon_id_pass_;
  correction::Correction::Ref map_muon_id_pass_unc_;
  correction::Correction::Ref map_muon_id_fail_;
  correction::Correction::Ref map_muon_id_fail_unc_;
  correction::Correction::Ref map_muon_veto_pass_;
  correction::Correction::Ref map_muon_veto_pass_unc_;
  correction::Correction::Ref map_muon_veto_fail_;
  correction::Correction::Ref map_muon_veto_fail_unc_; 
  correction::Correction::Ref map_pileup_;
  correction::Correction::Ref map_btag_;
  correction::Correction::Ref map_udsgtag_;
  correction::Correction::Ref map_jetpuid_;
  correction::Correction::Ref map_fakephoton_;
  correction::Correction::Ref map_ggf_nnlo_;
  std::unique_ptr<PhotonShapeWeighter> ph_shape_weighter_;
  std::unique_ptr<ZgBkgIsrWeighter> zgbkg_isr_weighter_;
  float btag_wp_loose_;
  float btag_wp_medium_;
  float btag_wp_tight_;
  BTagAlgo btag_algo_;
  //returns the b-tag discriminator for jet ijet from whichever pico branch
  //corresponds to btag_algo_
  float GetBTagDisc(pico_tree &pico, unsigned ijet);
  bool post_bpix_;
};

#endif
