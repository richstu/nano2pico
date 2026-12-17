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
#include "fake_photon_shape_weighter.hpp"
#include "pico_tree.hpp"

class EventWeighter{
public:
  EventWeighter(std::string year, bool isSignal, 
                const std::vector<float> &btag_wpts);

  void ElectronSF(pico_tree &pico);

  void ElectronMinisoSF(pico_tree &pico);

  void PhotonSF(pico_tree &pico);

  void MuonSF(pico_tree &pico);

  void MuonMinisoSF(pico_tree &pico);

  void PileupSF(pico_tree &pico);

  void bTaggingSF(pico_tree &pico);

  void jetpuIdSF(pico_tree &pico);

  void PhotonShapeSF(pico_tree &pico);

  void FakePhotonSF(pico_tree &pico);

  void FakePhotonShapeSF(pico_tree &pico);

  void ZISRSF(pico_tree &pico);

  void NNLOCorrection(pico_tree &pico);

private:
  std::string in_file_electron_;
  std::string in_file_photon_;
  std::string in_file_photon_low_;
  std::string in_file_photon_mceff_;
  std::string in_file_fakephoton_;
  std::string in_file_muon_;
  std::string in_file_pu_;
  std::string in_file_btag_;
  std::string in_file_btag_mceff_;
  std::string in_file_jetpuid_;
  std::string in_file_electron_iso0p10_;
  std::string in_file_electron_iso0p15_;
  std::string in_file_electron_reco_;
  std::string in_file_electron_mceff_;
  std::string in_file_muon_iso0p10_;
  std::string in_file_muon_iso0p15_;
  std::string in_file_ggf_nnlo_;
  std::string key_;
  std::string puName_;
  std::string year_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_reco_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_mceff_;
  std::unique_ptr<correction::CorrectionSet> cs_electron_bpixhole_;
  std::unique_ptr<correction::CorrectionSet> cs_photon_;
  std::unique_ptr<correction::CorrectionSet> cs_photon_low_;
  std::unique_ptr<correction::CorrectionSet> cs_photon_mceff_;
  std::unique_ptr<correction::CorrectionSet> cs_muon_;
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
  correction::Correction::Ref map_photon_mceff_;
  correction::Correction::Ref map_photon_mcunc_;
  correction::Correction::Ref map_photon_id_low_pass_;
  correction::Correction::Ref map_photon_id_low_pass_unc_;
  correction::Correction::Ref map_electron_id_pass_;
  correction::Correction::Ref map_electron_id_pass_unc_;
  correction::Correction::Ref map_electron_id_fail_;
  correction::Correction::Ref map_electron_id_fail_unc_;
  correction::Correction::Ref map_electron_hole_id_pass_;
  correction::Correction::Ref map_electron_hole_id_pass_unc_;
  correction::Correction::Ref map_electron_hole_id_fail_;
  correction::Correction::Ref map_electron_hole_id_fail_unc_;
  correction::Correction::Ref map_electron_reco_;
  correction::Correction::Ref map_electron_mceff_;
  correction::Correction::Ref map_electron_mcunc_;
  correction::Correction::Ref map_muon_id_pass_;
  correction::Correction::Ref map_muon_id_pass_unc_;
  correction::Correction::Ref map_muon_id_fail_;
  correction::Correction::Ref map_muon_id_fail_unc_;
  correction::Correction::Ref map_pileup_;
  correction::Correction::Ref map_btag_;
  correction::Correction::Ref map_udsgtag_;
  correction::Correction::Ref map_jetpuid_;
  correction::Correction::Ref map_fakephoton_;
  correction::Correction::Ref map_ggf_nnlo_;
  std::unique_ptr<PhotonShapeWeighter> ph_shape_weighter_;
  std::unique_ptr<ZgBkgIsrWeighter> zgbkg_isr_weighter_;
  std::unique_ptr<FakePhotonShapeWeighter> fake_ph_shape_weighter_;
  float btag_wp_loose_;
  float btag_wp_medium_;
  float btag_wp_tight_;
  bool post_bpix_;
  bool is_signal_;
};

#endif
