#ifndef L1Trigger_Phase2GMT_TPSAlgorithm_h
#define L1Trigger_Phase2GMT_TPSAlgorithm_h

#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTTrack_TrackWord.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/L1TMuonPhase2/interface/MuonStub.h"
#include "DataFormats/L1TMuonPhase2/interface/TrackerMuon.h"
#include "DataFormats/L1TMuonPhase2/interface/SAMuon.h"
#include "DataFormats/L1Trigger/interface/L1TObjComparison.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "L1Trigger/Phase2L1GMT/interface/ConvertedTTTrack.h"
#include "L1Trigger/Phase2L1GMT/interface/PreTrackMatchedMuon.h"
#include "L1Trigger/Phase2L1GMT/interface/TPSLUTs.h"
#include <algorithm>
#include <array>
#include <iostream>
#include <utility>

namespace Phase2L1GMT {

  const unsigned int PHISHIFT = BITSPHI - BITSSTUBCOORD;
  const unsigned int ETASHIFT = BITSETA - BITSSTUBETA;

  const unsigned int BITSHIFTPHIPROP1 = 9;
  constexpr unsigned int BITSHIFTPHIPROP2[NTFLAYERS] = {24, 23, 24, 24, 24, 24, 24, 24, 24, 24};
  //layers 8 and 9 currently don't use a 3rd prop coeff, so give them placeholder values here and LUTs full of 0 in emulator
  constexpr unsigned int BITSHIFTPHIPROP3[NTFLAYERS] = {22, 22, 22, 23, 22, 20, 23, 20, 0, 0};
  const bool NEGATIVEPHIPROP3BARREL[NTFLAYERS] = {false, false, false, true, false, true, false, true, true};
  const bool NEGATIVEPHIPROP3ENDCAP[NTFLAYERS] = {false, false, true, true, true, true, false, false, false, false};
  //cutoff values for piecewise prop function. 14 encodes no piecewise since |k| <= 2^14
  constexpr unsigned int BITSHIFTCURVSCALEPHIBARREL[NTFLAYERS] = {12, 12, 12, 12, 12, 12, 12, 11, 14, 14};
  constexpr unsigned int BITSHIFTCURVSCALEPHIENDCAP[NTFLAYERS] = {14, 14, 13, 13, 12, 12, 14, 14, 14, 14};
  //phi resolution is a + b*|k| with a min and max acceptable value, approximated from sqrt(a^2 + (bk)^2)
  constexpr unsigned int BITSHIFTPHIRES1[NTFLAYERS] = {11, 11, 11, 11, 11, 10, 11, 10, 11, 11};

  //for every layer with 2 eta prop coeffs we should have bitsprop1 > bitsprop2 - this should be true for any reasonable eta propagation and the intermediate bit width calcs rely on it
  constexpr unsigned int BITSHIFTETAPROP1[NTFLAYERS] = {26, 26, 24, 24, 24, 24, 24, 24, 24, 24};
  constexpr unsigned int BITSHIFTETAPROP2[NTFLAYERS] = {23, 23, 20, 20, 20, 20, 19, 19, 19, 19};
  constexpr unsigned int BITSHIFTCURVSCALEETABARREL[NTFLAYERS] = {12, 12, 12, 12, 12, 12, 13, 13, 14, 14};
  constexpr unsigned int BITSHIFTCURVSCALEETAENDCAP[NTFLAYERS] = {14, 14, 13, 13, 13, 13, 13, 13, 13, 13};
  //barrel station 4 has no theta digi and therefore must be treated differently for eta prop
  constexpr bool BARREL4TFLAYER[NTFLAYERS] = {false, false, false, false, false, false, true, true, false, false};
  //barrel hits without theta digi need larger resolution
  const ap_uint<BITSSIGMAETA> BARRELHALFWIDTHS[NTFLAYERS] = {12, 12, 10, 10, 8, 8, 7, 7, 0, 0};
  //eta resolution is same form as phi resolution, but a is stored with fewer bits than its integer value so it is shifted left
  constexpr unsigned int BITSHIFTETARES0[NTFLAYERS] = {1, 0, 1, 0, 1, 0, 0, 2, 2, 0};
  const unsigned int BITSHIFTETARES1 = 11;

  //enough bits to hold the products of the propagation coefficients with powers of the curvature before shifting (all unsigned)
  const unsigned int BITSPROPCOORDFULLK = BITSPROPCOORD + BITSTTCURV - 1;
  const unsigned int BITSPROPCOORDFULLK2 = BITSPROPCOORD + BITSTTCURV2;
  const unsigned int BITSDELTACOORD = BITSPHI - 2; //phi propagation must be less than 90 degrees for muon to escape solenoid
  const ap_uint<BITSDELTACOORD> DELTACOORDMAX = ~ap_uint<BITSDELTACOORD>(0);
  const ap_uint<BITSSIGMACOORD> SIGMACOORDMAX = 27; //chosen so that match qualities can naturally fit in 7 - delta/4 and bottom at 1
  const ap_uint<BITSSIGMACOORD> SIGMACOORDMIN = 2;
  //analogus pieces for eta prop
  const unsigned int BITSPROPETAFULLK2 = BITSPROPETA + BITSTTCURV2;
  const unsigned int BITSDELTAETA = BITSETA - 3; //empirically chosen to be large enough
  const ap_uint<BITSDELTAETA> DELTAETAMAX = ~ap_uint<BITSDELTAETA>(0);
  const ap_uint<BITSSIGMAETA> SIGMAETAMAX = ~ap_uint<BITSSIGMAETA>(0);
  const ap_uint<BITSSIGMAETA> SIGMAETAMIN = 2;

  //bit widths of the intermediate propagation terms in one tf layer, following from the widths of their operands
  //the cutoff (barrel or endcap) is only known at runtime from eta, so shifts by it use the larger of the layer's two cutoffs
  template <unsigned int layer>
  struct PropagationBits {
    static constexpr int cPhi = std::max(BITSHIFTCURVSCALEPHIBARREL[layer], BITSHIFTCURVSCALEPHIENDCAP[layer]);
    static constexpr int cEta = std::max(BITSHIFTCURVSCALEETABARREL[layer], BITSHIFTCURVSCALEETAENDCAP[layer]);

    //phi
    static constexpr int BITSDPHI1 = BITSPROPCOORDFULLK - BITSHIFTPHIPROP1;
    //since the cutoff, if used, must have strictly fewer bits than k, it turns out that the upper bound for dphi2 bits is always given by the below cutoff case
    static constexpr int BITSDPHI2 = BITSPROPCOORDFULLK2 - (BITSHIFTPHIPROP2[layer] - 1);
    static constexpr int BITSDPHI3FULL = BITSPROPCOORD + 2 * cPhi;
    static constexpr int BITSDPHI3 = BITSDPHI3FULL - BITSHIFTPHIPROP2[layer];
    //unreachable k_cutoffs are code for no piecewise propagation --> no dphi4
    static constexpr bool hasDphi4 = !((BITSHIFTCURVSCALEPHIBARREL[layer] >= BITSTTCURV - 1) && (BITSHIFTCURVSCALEPHIENDCAP[layer] >= BITSTTCURV - 1));
    //0 as a placeholder for layers without dphi4
    static constexpr int BITSDPHI4 = hasDphi4 ? int(BITSPROPCOORDFULLK2) - (int(BITSHIFTPHIPROP3[layer]) - 1) : 0;
    //sum of 4 (or 3) terms with a sign bit
    static constexpr int BITSDPHI = std::max({BITSDPHI1, BITSDPHI2, BITSDPHI3, BITSDPHI4}) + 2 + 1;

    //eta
    //bit sizes for computing the (d - c) term for eta
    static constexpr int BITSPROPETACOMPARE = BITSHIFTETAPROP1[layer] - BITSHIFTETAPROP2[layer];
    static constexpr int BITSPROP2ETAPAD = BITSPROPETA + BITSPROPETACOMPARE;
    static constexpr int BITSPROPETADIFF = BITSPROP2ETAPAD + 1; //signed difference of positives needs one extra bit for sign but will never surpass previous magnitudes
    //propdiff is shifted by 2*k_cutoff - shift1, which can go either way, so deta1Full also has to hold propdiff itself
    static constexpr int BITSDETA1FULL = BITSPROPETADIFF + std::max(0, int(2 * cEta - BITSHIFTETAPROP1[layer]));
    static constexpr int BITSDETA1 = BITSPROPETADIFF + 2 * cEta - BITSHIFTETAPROP1[layer];
    static constexpr int BITSDETA2FULL = BITSPROPETADIFF + BITSTTCURV - 1;
    static constexpr int BITSDETA2 = BITSDETA2FULL + 1 + cEta - BITSHIFTETAPROP1[layer];
    static constexpr int BITSDETA3 = BITSPROPETAFULLK2 - (BITSHIFTETAPROP2[layer] - 1);
    //below the cutoff a single unsigned term, above it a sum of 3 terms where deta3 needs a sign bit to be added to the others
    //since deta1 and deta2 always have opposing sign, we know deta1+deta2 will never need more bits than the max of deta1 and deta2 --> +1 instead of +2 below
    static constexpr int BITSDETA = std::max(int(BITSPROPETAFULLK2 - (BITSHIFTETAPROP1[layer] - 1)), int(std::max({BITSDETA1, BITSDETA2, BITSDETA3 + 1}) + 1));
  };

  //tolerances for two premuons with the same stubs to count as duplicates of each other in cleanAll (hardware units)
  //duplicate L1 tracks of one muon differ by a few units in eta, phi and z0 and by a few percent in pt
  const unsigned int DUPLICATEPTRELSHIFT = 4;
  const ap_uint<BITSETA - 1> DUPLICATEETATOL = 15;
  const ap_uint<BITSPHI - 1> DUPLICATEPHITOL = 3;
  const ap_uint<BITSZ0 - 1> DUPLICATEZ0TOL = 15;

  //barrel stubs in the phib layers carry no phi of their own and only match alongside their phi partner in the layer below
  inline bool isPhibStub(const l1t::MuonStubRef& stub) {
    return stub->isBarrel() && PHIBLAYERS[stub->tfLayer()];
  }

  struct propagation_t {
    ap_int<BITSSTUBCOORD> coord;
    ap_uint<BITSSIGMACOORD> sigma_coord;
    ap_int<BITSSTUBETA> eta;
    ap_uint<BITSSIGMAETA> sigma_eta;
    ap_uint<1> valid;
    ap_uint<1> is_barrel;
  };

  struct match_t {
    ap_uint<BITSSINGLEMATCHQUALITY> quality;
    ap_uint<BITSSTUBID> id;
    ap_uint<1> valid;
    bool isGlobal = false;
    l1t::SAMuonRef muRef;
    l1t::MuonStubRef stubRef;
  };

  class TPSAlgorithm {
  public:
    explicit TPSAlgorithm(const edm::ParameterSet& iConfig);
    TPSAlgorithm() = delete;
    ~TPSAlgorithm() = default;

    std::vector<PreTrackMatchedMuon> processNonant(const std::vector<ConvertedTTTrack>& convertedTracks,
                                                   const l1t::MuonStubRefVector& stubs) const;

    std::vector<PreTrackMatchedMuon> cleanNeighbor(const std::vector<PreTrackMatchedMuon>& muons,
                                                   const std::vector<PreTrackMatchedMuon>& muonsPrevious,
                                                   const std::vector<PreTrackMatchedMuon>& muonsNext,
                                                   bool equality) const;
    std::vector<PreTrackMatchedMuon> cleanAll(std::vector<PreTrackMatchedMuon>& muons) const;
    std::vector<l1t::TrackerMuon> convert(const std::vector<PreTrackMatchedMuon>& muons, const uint maximum) const;
    bool outputGT(std::vector<l1t::TrackerMuon>& muons) const;
    void SetQualityBits(std::vector<l1t::TrackerMuon>& muons) const;
    std::vector<l1t::TrackerMuon> sort(std::vector<l1t::TrackerMuon>& muons, uint maximum) const;

  private:
    int verbose_;
    propagation_t propagate(const ConvertedTTTrack& track, uint layer) const;
    template <unsigned int layer>
    propagation_t propagate(const ConvertedTTTrack& track) const;
    ap_uint<BITSSIGMAETA + 1> deltaEta(const ap_int<BITSSTUBETA>& eta1, const ap_int<BITSSTUBETA>& eta2) const;
    ap_uint<BITSSIGMACOORD + 1> deltaCoord(const ap_int<BITSSTUBCOORD>& phi1, const ap_int<BITSSTUBCOORD>& phi2) const;
    match_t match(const propagation_t prop, const l1t::MuonStubRef& stub, uint trackID) const;
    match_t propagateAndMatch(const ConvertedTTTrack& track, const l1t::MuonStubRef& stub, uint trackID) const;
    match_t getBest(const std::vector<match_t>& matches) const;
    PreTrackMatchedMuon processTrack(const ConvertedTTTrack&, const l1t::MuonStubRefVector&) const;
    ap_uint<NTFLAYERS> cleanMuon(const PreTrackMatchedMuon& mu, const PreTrackMatchedMuon& other, bool eq) const;
    bool isDuplicate(const PreTrackMatchedMuon& mu, const PreTrackMatchedMuon& other) const;
    void matchingInfos(const std::vector<match_t>& matchInfo,
                       PreTrackMatchedMuon& muon,
                       ap_uint<BITSMATCHQUALITY>& quality) const;
    std::vector<PreTrackMatchedMuon> clean(const std::vector<PreTrackMatchedMuon>& muons) const;
  };
}  // namespace Phase2L1GMT

#endif
