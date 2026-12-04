#ifndef PHASE2GMT_PRETRACKMATCHEDMUON
#define PHASE2GMT_PRETRACKMATCHEDMUON

#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "DataFormats/L1TMuonPhase2/interface/Constants.h"
#include "DataFormats/L1TMuonPhase2/interface/MuonStub.h"
#include "DataFormats/L1TMuonPhase2/interface/SAMuon.h"
#include "DataFormats/Common/interface/Ptr.h"
#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTStub.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/Phase2TrackerDigi/interface/Phase2TrackerDigi.h"
#include "DataFormats/TrackerCommon/interface/TrackerTopology.h"
#include "DataFormats/L1Trigger/interface/Vertex.h"

#include <array>
#include <vector>

namespace Phase2L1GMT {

  class PreTrackMatchedMuon {
  public:
    PreTrackMatchedMuon(const uint& charge,
                        const uint& pt,
                        const int& eta,
                        const int& phi,
                        const int& z0,
                        const int& d0,
                        const uint& beta = 15)
        : charge_(charge),
          pt_(pt),
          eta_(eta),
          phi_(phi),
          z0_(z0),
          d0_(d0),
          beta_(beta),
          isGlobal_(false),
          quality_(0),
          matchMask_(0),
          valid_(false) {
      layerQualities_.fill(0);
      stubIDs_.fill(4095);
    }

    // bits in the word: valid, charge, pt, phi, eta, z0, d0, isGlobal, beta, (quality, stub ID, match) per layer, quality
    static constexpr int BITSWORD = 1 + 1 + BITSPT + BITSPHI + BITSETA + BITSZ0 + BITSD0 + 1 + BITSMUONBETA +
                                    NTFLAYERS * (BITSSINGLEMATCHQUALITY + BITSSTUBID + 1) + BITSMATCHQUALITY;

    const uint charge() const { return charge_; }
    const uint pt() const { return pt_; }
    const int eta() const { return eta_; }
    const int phi() const { return phi_; }
    const int z0() const { return z0_; }
    const int d0() const { return d0_; }
    const uint beta() const { return beta_; }

    bool isGlobalMuon() const { return isGlobal_; }
    const uint layerQuality(uint layer) const { return layerQualities_[layer]; }
    const uint quality() const { return quality_; }
    const float offline_pt() const { return offline_pt_; }
    const float offline_eta() const { return offline_eta_; }
    const float offline_phi() const { return offline_phi_; }

    const uint stubID(uint layer) const { return stubIDs_[layer]; }
    const std::array<uint, NTFLAYERS>& stubIDs() const { return stubIDs_; }
    const uint matchMask() const { return matchMask_; }

    bool valid() const { return valid_; }
    void setLayerQuality(uint layer, uint quality) { layerQualities_[layer] = quality; }
    void setQuality(uint quality) { quality_ = quality; }
    void setValid(bool v) { valid_ = v; }

    void setOfflineQuantities(float pt, float eta, float phi) {
      offline_pt_ = pt;
      offline_eta_ = eta;
      offline_phi_ = phi;
    }

    void addMuonRef(const l1t::SAMuonRef& ref) { muRef_.push_back(ref); }

    void resetGlobal() { isGlobal_ = false; }

    const l1t::SAMuonRefVector& muonRef() const { return muRef_; }
    void addStub(const l1t::MuonStubRef& stub, uint mask, uint quality) {
      stubs_.push_back(stub);
      uint layer = stub->tfLayer();
      if (layer < NTFLAYERS) {
        stubIDs_[layer] = stub->address();
        matchMask_ = matchMask_ | (mask << layer);
        layerQualities_[layer] = quality;
      }
    }

    void setCleanMask(const uint cleanMask) { cleanMask_ = cleanMask; }
    const uint cleanMask() const { return cleanMask_; }

    const l1t::MuonStubRefVector& stubs() const { return stubs_; }

    void setTrkPtr(const edm::Ptr<TTTrack<Ref_Phase2TrackerDigi_>>& trkPtr) { trkPtr_ = trkPtr; }

    const edm::Ptr<TTTrack<Ref_Phase2TrackerDigi_>> trkPtr() const { return trkPtr_; }

    uint64_t lsb() const {
      wordtype w = 0;
      int bstart = 0;
      bstart = wordconcat<wordtype>(w, bstart, charge_ & 0x1, 1);
      bstart = wordconcat<wordtype>(w, bstart, pt_, BITSPT);
      bstart = wordconcat<wordtype>(w, bstart, phi_, BITSPHI);
      bstart = wordconcat<wordtype>(w, bstart, eta_, BITSETA);
      bstart = wordconcat<wordtype>(w, bstart, z0_, BITSZ0);
      wordconcat<wordtype>(w, bstart, d0_, BITSD0);
      return w.to_int();
    }

    const ap_uint<BITSWORD> word() const {
      ap_uint<BITSWORD> w = 0;
      int bstart = 0;
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, valid_, 1);
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, charge_, 1);
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, pt_, BITSPT);
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, phi_, BITSPHI);
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, eta_, BITSETA);
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, z0_, BITSZ0);
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, d0_, BITSD0);
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, isGlobal_, 1);
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, beta_, BITSMUONBETA);
      for (uint i = 0; i < NTFLAYERS; ++i) {
        bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, layerQualities_[i], BITSSINGLEMATCHQUALITY);
        bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, stubIDs_[i], BITSSTUBID);
        bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, ((matchMask_ >> i) & 0b1), 1);
      }
      bstart = wordconcat<ap_uint<BITSWORD>>(w, bstart, quality_, BITSMATCHQUALITY);

      return w;
    }

    void print(std::string module = "PreTrackMatchedMuon", uint spaces = 0, bool label = true) const {
      std::string lab = "";
      lab.append(spaces, ' ');
      if (label)
        lab.append("TPS premuon:    ");
      std::string chargeSign = (charge_ == 0) ? "+1" : "-1";
      {  //scoped so the header is sent before the stub printouts
        edm::LogInfo out(module);
        out << lab << "charge = " << chargeSign << " (" << charge_ << ")"
            << ",    "
            << "pt = " << offline_pt_ << " (" << pt_ << ")"
            << ",    "
            << "phi = " << offline_phi_ << " (" << phi_ << ")"
            << ",    "
            << "eta = " << offline_eta_ << " (" << eta_ << ")"
            << ","
            << "\n"
            << std::setfill(' ') << std::setw(lab.length()) << " "
            << "z0 = " << z0_ << ",    "
            << "d0 = " << d0_ << ",    "
            << "isGlobal = " << isGlobal_ << ",    "
            << "beta = " << beta_ << ","
            << "\n"
            << std::setfill(' ') << std::setw(lab.length()) << " ";
        for (uint i = 0; i < NTFLAYERS; ++i)
          out << "stubID" << i << " = " << stubIDs_[i] << ",    ";
        out << "\n"
            << std::setfill(' ') << std::setw(lab.length()) << " "
            << "quality = " << quality_;
        for (uint i = 0; i < NTFLAYERS; ++i)
          out << ",    quality" << i << " = " << layerQualities_[i];
        out << "\n"
            << std::setfill(' ') << std::setw(spaces + 4) << " "
            << "Stubs: " << std::flush;
      }
      for (const auto& stub : stubs_) {
        stub->printHybridStub(module, spaces + 8, false);
        stub->printHybridStubWord(module, spaces + 12, true);
      }
    }

    void printWord(std::string module = "PreTrackMatchedMuon", uint spaces = 0, bool label = true) const {
      std::string lab = "";
      lab.append(spaces, ' ');
      if (label)
        lab.append("TPS premuon word = ");
      ap_uint<BITSWORD> w = word();
      edm::LogInfo out(module);
      out << lab << std::setfill('0') << std::setw((BITSWORD % 64 + 3) / 4) << std::hex
          << (long long unsigned int)((w >> (64 * (BITSWORD / 64))).to_uint64());
      for (int i = BITSWORD / 64 - 1; i >= 0; --i)
        out << std::setfill('0') << std::setw(16) << std::hex << (long long unsigned int)((w >> (64 * i)).to_uint64());
      out << std::flush;
    }

  private:
    uint charge_;
    uint pt_;
    int eta_;
    int phi_;
    int z0_;
    int d0_;
    uint beta_;
    bool isGlobal_;
    std::array<uint, NTFLAYERS> layerQualities_;  //qualities of the matches in the individual tf layers
    uint quality_;
    float offline_pt_;
    float offline_eta_;
    float offline_phi_;
    std::array<uint, NTFLAYERS> stubIDs_;
    uint matchMask_;
    uint cleanMask_;

    bool valid_;
    l1t::MuonStubRefVector stubs_;
    l1t::SAMuonRefVector muRef_;
    edm::Ptr<TTTrack<Ref_Phase2TrackerDigi_>> trkPtr_;
  };
}  // namespace Phase2L1GMT

#endif
