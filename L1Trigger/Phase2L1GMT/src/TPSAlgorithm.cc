#include "L1Trigger/Phase2L1GMT/interface/TPSAlgorithm.h"

using namespace Phase2L1GMT;

TPSAlgorithm::TPSAlgorithm(const edm::ParameterSet& iConfig) : verbose_(iConfig.getParameter<int>("verbose")) {}

std::vector<PreTrackMatchedMuon> TPSAlgorithm::processNonant(const std::vector<ConvertedTTTrack>& convertedTracks,
                                                             const l1t::MuonStubRefVector& stubs) const {
  std::vector<PreTrackMatchedMuon> preMuons;
  for (const auto& track : convertedTracks) {
    PreTrackMatchedMuon mu = processTrack(track, stubs);
    if (mu.valid() && preMuons.size() < 16)
      preMuons.push_back(mu);
  }
  return preMuons;
}

std::vector<PreTrackMatchedMuon> TPSAlgorithm::cleanNeighbor(const std::vector<PreTrackMatchedMuon>& muons,
                                                             const std::vector<PreTrackMatchedMuon>& muonsPrevious,
                                                             const std::vector<PreTrackMatchedMuon>& muonsNext,
                                                             bool equality) const {
  std::vector<PreTrackMatchedMuon> out;

  if (muons.empty())
    return out;

  if (verbose_ == 1) {
    edm::LogInfo("TPSAlgo") << "-----Cleaning Up Muons in the neighbours";
    edm::LogInfo("TPSAlgo") << "Before:";
  }

  for (uint i = 0; i < muons.size(); ++i) {
    if (verbose_ == 1) {
      muons[i].print();
    }
    ap_uint<NTFLAYERS> mask = 0x3ff;
    for (uint j = 0; j < muonsPrevious.size(); ++j) {
      mask = mask & cleanMuon(muons[i], muonsPrevious[j], equality);
    }
    for (uint j = 0; j < muonsNext.size(); ++j) {
      mask = mask & cleanMuon(muons[i], muonsNext[j], equality);
    }
    if (mask) {
      if (verbose_ == 1)
        edm::LogInfo("TPSAlgo") << "kept";
      out.push_back(muons[i]);
    } else {
      if (verbose_ == 1)
        edm::LogInfo("TPSAlgo") << "discarded";
    }
  }
  return out;
}

std::vector<PreTrackMatchedMuon> TPSAlgorithm::cleanAll(std::vector<PreTrackMatchedMuon>& muons) const {
  std::vector<PreTrackMatchedMuon> out;

  if (muons.empty())
    return out;

  if (verbose_ == 1) {
    edm::LogInfo("TPSAlgo") << "-----Cleaning Up Muons in all regions";
    edm::LogInfo("TPSAlgo") << "Before:";
  }

  for (uint i = 0; i < muons.size(); ++i) {
    if (verbose_ == 1) {
      muons[i].print();
    }
    ap_uint<NTFLAYERS> mask = 0x3ff;
    for (uint j = 0; j < muons.size(); ++j) {
      if (i == j)
        continue;
      bool muons_equal = isDuplicate(muons[i], muons[j]);
      bool equality = (muons_equal && (i < j));
      mask = mask & cleanMuon(muons[i], muons[j], equality);  //only the first duplicate survives
    }
    muons[i].setCleanMask(mask);
    if (mask) {
      if (verbose_ == 1)
        edm::LogInfo("TPSAlgo") << "kept";
      out.push_back(muons[i]);
    } else {
      if (verbose_ == 1)
        edm::LogInfo("TPSAlgo") << "discarded";
    }
  }
  return out;
}

std::vector<l1t::TrackerMuon> TPSAlgorithm::convert(const std::vector<PreTrackMatchedMuon>& muons,
                                                    const uint maximum) const {
  std::vector<l1t::TrackerMuon> out;
  for (const auto& mu : muons) {
    if (out.size() == maximum)
      break;
    l1t::TrackerMuon muon(mu.trkPtr(), mu.charge(), mu.pt(), mu.eta(), mu.phi(), mu.z0(), mu.d0(), mu.quality());
    muon.setMuonRef(mu.muonRef());
    for (const auto& stub : mu.stubs()) {
      if (mu.cleanMask() & (1 << stub->tfLayer()))
        muon.addStub(stub);
    }

    if (verbose_ == 1) {
      edm::LogInfo("TPSAlgo") << "PreTrackMatchedMuon: "
                              << "\n"
                              << "    charge = " << mu.charge() << "\n"
                              << "    stub ids: "
                              << "\n"
                              << std::flush;
      for (uint i = 0; i < NTFLAYERS; ++i)
        edm::LogInfo("TPSAlgo") << "        id" << i << " = " << mu.stubID(i) << "\n" << std::flush;
      edm::LogInfo("TPSAlgo") << "    stub addresses: "
                              << "\n"
                              << std::flush;
      for (const auto& stub : mu.stubs())
        edm::LogInfo("TPSAlgo") << "        " << stub->address() << "\n" << std::flush;
      edm::LogInfo("TPSAlgo") << "\n"
                              << "TrackerMuon: "
                              << "\n"
                              << "    charge   = " << muon.charge() << "\n"
                              << "    hwCharge = " << muon.hwCharge() << "\n"
                              << "    stub addresses: "
                              << "\n"
                              << std::flush << std::hex << muon.word()[1] << "\n"
                              << std::hex << muon.word()[0] << std::flush;
      for (const auto& stub : muon.stubs())
        edm::LogInfo("TPSAlgo") << "        " << stub->address() << "\n" << std::flush;
      edm::LogInfo("TPSAlgo") << "\n\n\n" << std::flush;
    }

    uint matches = 0;
    uint matchMask = mu.matchMask();
    uint cleanMask = mu.cleanMask();

    for (uint i = 0; i < NTFLAYERS; i = i + 1) {
      if ((cleanMask & (1 << i)) && (matchMask & (1 << i)))
        matches++;
    }
    muon.setNumberOfMatches(matches);
    out.push_back(muon);

    if (verbose_ == 1) {
      edm::LogInfo("TPSAlgo") << "Final Muon:" << std::flush;
      muon.print();
    }
  }
  return out;
}

void TPSAlgorithm::SetQualityBits(std::vector<l1t::TrackerMuon>& muons) const {
  for (auto& mu : muons) {
    // A preliminary suggestion. Need feedback from the menu group
    bool veryloose = mu.numberOfMatches() > 0;
    bool loose = mu.numberOfMatches() > 1;
    bool medium = mu.stubs().size() > 1;
    bool tight = mu.numberOfMatches() > 2;
    int qualbit = 0;
    qualbit = (veryloose << 0) | (loose << 1) | (medium << 2) | (tight << 3);
    mu.setHwQual(qualbit);
  }
}

bool TPSAlgorithm::outputGT(std::vector<l1t::TrackerMuon>& muons) const {
  for (auto& mu : muons) {
    wordtype word1 = 0;
    wordtype word2 = 0;

    int bstart = 0;
    bstart = wordconcat<wordtype>(word1, bstart, mu.hwPt(), BITSGTPT);
    bstart = wordconcat<wordtype>(word1, bstart, mu.hwPhi(), BITSGTPHI);
    bstart = wordconcat<wordtype>(word1, bstart, mu.hwEta(), BITSGTETA);
    bstart = wordconcat<wordtype>(word1, bstart, mu.hwZ0(), BITSGTZ0);
    wordconcat<wordtype>(word1, bstart, (mu.hwD0() >> 2), BITSGTD0);

    bstart = 0;
    bstart = wordconcat<wordtype>(word2, bstart, mu.hwCharge(), 1);
    bstart = wordconcat<wordtype>(word2, bstart, mu.hwQual(), BITSGTQUAL);
    bstart = wordconcat<wordtype>(word2, bstart, mu.hwIso(), BITSGTISO);
    wordconcat<wordtype>(word2, bstart, mu.hwBeta(), BITSGTBETA);

    std::array<uint64_t, 2> wordout = {{word1, word2}};
    mu.setWord(wordout);
  }
  return true;
}

std::vector<l1t::TrackerMuon> TPSAlgorithm::sort(std::vector<l1t::TrackerMuon>& muons, uint maximum) const {
  if (muons.size() < 2)
    return muons;

  std::sort(muons.begin(), muons.end(), [](l1t::TrackerMuon a, l1t::TrackerMuon b) { return a.hwPt() > b.hwPt(); });
  std::vector<l1t::TrackerMuon> out{muons.begin(), muons.begin() + (maximum < muons.size() ? maximum : muons.size())};

  return out;
}

template <unsigned int layer>
propagation_t TPSAlgorithm::propagate(const ConvertedTTTrack& track) const {
  using Bits = PropagationBits<layer>;

  static const std::array<const ap_uint<BITSPROPCOORD>*, NTFLAYERS> lt_prop1_phi = {{lt_prop1_0_phi,
                                                                                     lt_prop1_1_phi,
                                                                                     lt_prop1_2_phi,
                                                                                     lt_prop1_3_phi,
                                                                                     lt_prop1_4_phi,
                                                                                     lt_prop1_5_phi,
                                                                                     lt_prop1_6_phi,
                                                                                     lt_prop1_7_phi,
                                                                                     lt_prop1_8_phi,
                                                                                     lt_prop1_9_phi}};
  static const std::array<const ap_uint<BITSPROPCOORD>*, NTFLAYERS> lt_prop2_phi = {{lt_prop2_0_phi,
                                                                                     lt_prop2_1_phi,
                                                                                     lt_prop2_2_phi,
                                                                                     lt_prop2_3_phi,
                                                                                     lt_prop2_4_phi,
                                                                                     lt_prop2_5_phi,
                                                                                     lt_prop2_6_phi,
                                                                                     lt_prop2_7_phi,
                                                                                     lt_prop2_8_phi,
                                                                                     lt_prop2_9_phi}};
  static const std::array<const ap_uint<BITSPROPCOORD>*, NTFLAYERS> lt_prop3_phi = {{lt_prop3_0_phi,
                                                                                     lt_prop3_1_phi,
                                                                                     lt_prop3_2_phi,
                                                                                     lt_prop3_3_phi,
                                                                                     lt_prop3_4_phi,
                                                                                     lt_prop3_5_phi,
                                                                                     lt_prop3_6_phi,
                                                                                     lt_prop3_7_phi,
                                                                                     lt_dummy_phi,
                                                                                     lt_dummy_phi}};

  static const std::array<const ap_uint<BITSPROPSIGMACOORD_A>*, NTFLAYERS> lt_res0_phi = {{lt_res0_0_phi,
                                                                                           lt_res0_1_phi,
                                                                                           lt_res0_2_phi,
                                                                                           lt_res0_3_phi,
                                                                                           lt_res0_4_phi,
                                                                                           lt_res0_5_phi,
                                                                                           lt_res0_6_phi,
                                                                                           lt_res0_7_phi,
                                                                                           lt_res0_8_phi,
                                                                                           lt_res0_9_phi}};
  static const std::array<const ap_uint<BITSPROPSIGMACOORD_B>*, NTFLAYERS> lt_res1_phi = {{lt_res1_0_phi,
                                                                                           lt_res1_1_phi,
                                                                                           lt_res1_2_phi,
                                                                                           lt_res1_3_phi,
                                                                                           lt_res1_4_phi,
                                                                                           lt_res1_5_phi,
                                                                                           lt_res1_6_phi,
                                                                                           lt_res1_7_phi,
                                                                                           lt_res1_8_phi,
                                                                                           lt_res1_9_phi}};

  static const std::array<const ap_uint<BITSPROPETA>*, NTFLAYERS> lt_prop1_eta = {{lt_prop1_0_eta,
                                                                                     lt_prop1_1_eta,
                                                                                     lt_prop1_2_eta,
                                                                                     lt_prop1_3_eta,
                                                                                     lt_prop1_4_eta,
                                                                                     lt_prop1_5_eta,
                                                                                     lt_prop1_6_eta,
                                                                                     lt_prop1_7_eta,
                                                                                     lt_prop1_8_eta,
                                                                                     lt_prop1_9_eta}};
  static const std::array<const ap_uint<BITSPROPETA>*, NTFLAYERS> lt_prop2_eta = {{lt_prop2_0_eta,
                                                                                     lt_prop2_1_eta,
                                                                                     lt_prop2_2_eta,
                                                                                     lt_prop2_3_eta,
                                                                                     lt_prop2_4_eta,
                                                                                     lt_prop2_5_eta,
                                                                                     lt_prop2_6_eta,
                                                                                     lt_prop2_7_eta,
                                                                                     lt_prop2_8_eta,
                                                                                     lt_prop2_9_eta}};

  static const std::array<const ap_uint<BITSPROPSIGMAETA_A>*, NTFLAYERS> lt_res0_eta = {{lt_res0_0_eta,
                                                                                           lt_res0_1_eta,
                                                                                           lt_res0_2_eta,
                                                                                           lt_res0_3_eta,
                                                                                           lt_res0_4_eta,
                                                                                           lt_res0_5_eta,
                                                                                           lt_res0_6_eta,
                                                                                           lt_res0_7_eta,
                                                                                           lt_res0_8_eta,
                                                                                           lt_res0_9_eta}};
  static const std::array<const ap_uint<BITSPROPSIGMAETA_B>*, NTFLAYERS> lt_res1_eta = {{lt_res1_0_eta,
                                                                                           lt_res1_1_eta,
                                                                                           lt_res1_2_eta,
                                                                                           lt_res1_3_eta,
                                                                                           lt_res1_4_eta,
                                                                                           lt_res1_5_eta,
                                                                                           lt_res1_6_eta,
                                                                                           lt_res1_7_eta,
                                                                                           lt_res1_8_eta,
                                                                                           lt_res1_9_eta}};

  uint reducedAbsEta = track.abseta() / 8;

  //Propagate to layers
  ap_uint<BITSPROPCOORD> prop1_phi = lt_prop1_phi[layer][reducedAbsEta];
  ap_uint<BITSPROPCOORD> prop2_phi = lt_prop2_phi[layer][reducedAbsEta];
  ap_uint<BITSPROPCOORD> prop3_phi = lt_prop3_phi[layer][reducedAbsEta];
  ap_uint<BITSPROPSIGMACOORD_A> res0_phi = lt_res0_phi[layer][reducedAbsEta];
  ap_uint<BITSPROPSIGMACOORD_B> res1_phi = lt_res1_phi[layer][reducedAbsEta];
  ap_uint<BITSPROPETA> prop1_eta = lt_prop1_eta[layer][reducedAbsEta];
  ap_uint<BITSPROPETA> prop2_eta = lt_prop2_eta[layer][reducedAbsEta];
  ap_uint<BITSPROPSIGMAETA_A> res0_eta = lt_res0_eta[layer][reducedAbsEta];
  ap_uint<BITSPROPSIGMAETA_B> res1_eta = lt_res1_eta[layer][reducedAbsEta];

  ap_uint<1> is_barrel = reducedAbsEta < BARRELLIMITS[layer] ? 1 : 0;
  ap_uint<1> is_phib = (is_barrel && PHIBLAYERS[layer]) ? 1 : 0;

  //the functional forms differ between the barrel and endcap parts of a layer
  uint curvScalePhi = is_barrel ? BITSHIFTCURVSCALEPHIBARREL[layer] : BITSHIFTCURVSCALEPHIENDCAP[layer];
  bool negativePhiProp3 = is_barrel ? NEGATIVEPHIPROP3BARREL[layer] : NEGATIVEPHIPROP3ENDCAP[layer];
  uint curvScaleEta = is_barrel ? BITSHIFTCURVSCALEETABARREL[layer] : BITSHIFTCURVSCALEETAENDCAP[layer];

  propagation_t out;
  ap_int<BITSTTCURV> k = track.curvature();
  ap_int<BITSPHI> phi = track.phi();

  //depending on how EXACTLY k is given to us (truncation down vs towards 0 vs rounding), this could overflow from maximal negative value
  //but with this is not a concern at the moment due to the 2 GeV track threshold we currently use with TPS
  ap_uint<BITSTTCURV - 1> absK = 0;
  if (k < 0) {
    absK = ap_uint<BITSTTCURV - 1>(-k);
  } else {
    absK = ap_uint<BITSTTCURV - 1>(k);
  }

  ap_uint<2 * BITSTTCURV - 2> k2All = k * k;  //to match firmware
  ap_uint<BITSTTCURV2> k2 = k2All / 2;

  //phi propagation, computed for |k| with every term truncated separately and given the sign of -k after
  //form of propagation is a 2nd order taylor series with recentering past a cutoff
  //phi propagation is -sign(k) * (c*|k| + d*k^2) for |k| up to a cutoff, -sign(k) * (c*|k| + d*k_cutoff^2 + 2d*k_cutoff*(|k| - k_cutoff) + s*e*(|k| - k_cutoff)^2) above it
  //here terms are rearranged to -sign(k) * (c|k| + 2*d*k_cutoff*|k| - d*k_cutoff^2 + s*e*(k**2 + k_cutoff^2 - 2*k_cutoff*|k|))
  //bit widths of each constituent dphi follow from the widths of its operands in PropagationBits
  ap_int<Bits::BITSDPHI> dphi = 0;
  ap_uint<Bits::BITSDPHI1> dphi1 = 0;
  ap_uint<Bits::BITSDPHI2> dphi2 = 0;
  ap_uint<Bits::BITSDPHI3> dphi3 = 0;

  ap_uint<BITSPROPCOORDFULLK> dphi1Full = prop1_phi * absK;
  dphi1 = dphi1Full >> BITSHIFTPHIPROP1;

  if (absK <= (1 << curvScalePhi)) {

    ap_uint<BITSPROPCOORDFULLK2> dphi2Full = prop2_phi * k2;
    dphi2 = dphi2Full >> (BITSHIFTPHIPROP2[layer] - 1); //because k2 already did one shift

    dphi = dphi1 + dphi2;

  } else {

    ap_uint<BITSPROPCOORDFULLK> dphi2Full = prop2_phi * absK;
    dphi2 = dphi2Full >> (BITSHIFTPHIPROP2[layer] - (curvScalePhi + 1)); //bitshiftphiprop2 should always be larger

    ap_uint<Bits::BITSDPHI3FULL> dphi3Full = prop2_phi;
    dphi3 = (dphi3Full << (2 * curvScalePhi)) >> BITSHIFTPHIPROP2[layer];

    if constexpr (!Bits::hasDphi4) {

      dphi = dphi1 + dphi2 - dphi3;

    } else {

      ap_uint<BITSTTCURV2> absKpad = absK;
      ap_uint<BITSTTCURV2> kDiff2 = k2 + ap_uint<BITSTTCURV2>(1 << (2 * curvScalePhi - 1)) - (absKpad << curvScalePhi);
      ap_uint<BITSPROPCOORDFULLK2> dphi4Full = prop3_phi * kDiff2;
      ap_uint<Bits::BITSDPHI4> absdphi4 = dphi4Full >> (BITSHIFTPHIPROP3[layer] - 1);
      ap_int<Bits::BITSDPHI4 + 1> dphi4 = 0;
      if (negativePhiProp3)
        dphi4 = -(ap_int<Bits::BITSDPHI4 + 1>(absdphi4));
      else
        dphi4 = ap_int<Bits::BITSDPHI4 + 1>(absdphi4);

      dphi = dphi1 + dphi2 - dphi3 + dphi4;

    }
  }

  if (dphi > DELTACOORDMAX)
    dphi = DELTACOORDMAX;
  else if (dphi < -DELTACOORDMAX)
    dphi = -DELTACOORDMAX;

  //subtract the "magnitude" (can be negative for phib) for positive k, add the "magnitude" for negative k
  if (k > 0)
    dphi = -dphi;

  //the barrel bending angle is propagated on its own, not added to the track phi
  //phib is calibrated in units of 2/4096 rad, the same precision relative to phib stubs as phi is to phi stubs
  if (is_phib)
    out.coord = (ap_int<BITSDELTACOORD + 1>(dphi) >> PHISHIFT);
  else
    out.coord = ((phi + ap_int<BITSDELTACOORD + 1>(dphi)) >> PHISHIFT);

  ap_uint<BITSPROPSIGMACOORD_B + BITSTTCURV - 1> bkphiFull = res1_phi * absK;
  ap_uint<BITSPROPSIGMACOORD_B + BITSTTCURV - BITSHIFTPHIRES1[layer]> resphiFull = res0_phi + (bkphiFull >> BITSHIFTPHIRES1[layer]);
  ap_uint<BITSPROPSIGMACOORD_B + BITSTTCURV - BITSHIFTPHIRES1[layer] - PHISHIFT> resphi = resphiFull >> PHISHIFT;
  if (resphi > SIGMACOORDMAX)
    out.sigma_coord = SIGMACOORDMAX;
  else if (resphi < SIGMACOORDMIN)
    out.sigma_coord = SIGMACOORDMIN;
  else
    out.sigma_coord = resphi;

  //eta propagation, computed for |k| with every term truncated separately and pushing |eta| outwards
  //bit widths follow from the widths of the operands in PropagationBits, with a sign bit to handle truncation giving -1 rarely
  //barrel outermost station (layers 6 and 7) stubs have no theta digi ==> handle separately explicitly
  //eta prop is like c*k^2 below cutoff or c*k_cutoff^2 + 2*c*k_cutoff*(|k|-k_cutoff) + d*(k-k_cutoff)^2
  //rearranged to (d-c)*k_cutoff^2 + (c-d)*|k|*2*k_cutoff + d*k^2

  ap_uint<BITSPROPSIGMAETA_B + BITSTTCURV - BITSHIFTETARES1 - ETASHIFT> reseta = 7; //only initialized here for verbose printout to cleanly see it for barrel4 case
  if (BARREL4TFLAYER[layer] && is_barrel) {

    out.eta = track.eta() / (1 << ETASHIFT);
    out.sigma_eta = 7; //halfway across one wheel since all hits will go to wheel center

  } else {

    ap_int<Bits::BITSDETA + 1> deta = 0; //signed to handle accidental -1 from truncation in small propagations
    if (absK <= (1 << curvScaleEta)) {

      ap_uint<BITSPROPETAFULLK2> detaFull = (prop1_eta * k2);
      deta = detaFull >> (BITSHIFTETAPROP1[layer] - 1);

    } else {

      ap_uint<Bits::BITSPROP2ETAPAD> prop2_eta_pad = prop2_eta;
      ap_uint<Bits::BITSPROP2ETAPAD> prop2_eta_shift = prop2_eta_pad << (BITSHIFTETAPROP1[layer] - BITSHIFTETAPROP2[layer]); //always have shift1 > shift2
      ap_int<Bits::BITSPROPETADIFF> propdiff = prop2_eta_shift - prop1_eta;
      ap_int<Bits::BITSDETA1FULL> deta1Full = propdiff;
      ap_int<Bits::BITSDETA1> deta1 = deta1Full << (int(2 * curvScaleEta - BITSHIFTETAPROP1[layer])); //can be left or right shift

      ap_int<Bits::BITSDETA2FULL> deta2Full = -propdiff * absK;
      ap_int<Bits::BITSDETA2> deta2 = deta2Full >> (BITSHIFTETAPROP1[layer] - curvScaleEta - 1); //always net right shift

      ap_uint<BITSPROPETAFULLK2> deta3Full = prop2_eta * k2;
      ap_uint<Bits::BITSDETA3> deta3 = deta3Full >> (BITSHIFTETAPROP2[layer] - 1);

      deta = deta1 + deta2 + deta3;

    }

    if (deta > DELTAETAMAX)
      deta = DELTAETAMAX;
    else if (deta < 0)
      deta = 0;
    
    //this sum can't overflow since high eta propagations are small
    ap_uint<BITSSTUBETA - 1> abspropeta = (track.abseta() + ap_uint<BITSDELTAETA>(deta)) >> ETASHIFT;
    if (track.eta() > 0)
      out.eta = abspropeta;
    else
      out.eta = -abspropeta;

    ap_uint<BITSPROPSIGMAETA_A + BITSHIFTETARES0[layer]> res0_eta_pad = res0_eta;
    ap_uint<BITSPROPSIGMAETA_A + BITSHIFTETARES0[layer]> aeta = res0_eta_pad << BITSHIFTETARES0[layer];
    ap_uint<BITSPROPSIGMAETA_B + BITSTTCURV - 1> bketaFull = res1_eta * absK;
    ap_uint<BITSPROPSIGMAETA_B + BITSTTCURV - BITSHIFTETARES1> resetaFull = aeta + (bketaFull >> BITSHIFTETARES1);
    reseta = resetaFull >> ETASHIFT;
    if (reseta > SIGMAETAMAX)
      out.sigma_eta = SIGMAETAMAX;
    else if (reseta < SIGMAETAMIN)
      out.sigma_eta = SIGMAETAMIN;
    else
      out.sigma_eta = reseta;
  }

  out.valid = 1;
  out.is_barrel = is_barrel;

  if (verbose_ == 1) {
    edm::LogInfo("TPSAlgo") << "Propagating to layer " << int(layer) << ":is barrel=" << out.is_barrel.to_int()
                            << " is phib=" << is_phib.to_int() << "  coord=" << out.coord.to_int() << "+-"
                            << out.sigma_coord.to_int() << " eta = " << out.eta.to_int() << " +- "
                            << out.sigma_eta.to_int();

    edm::LogInfo("TPSAlgo") << "----- breakout of sigma coord : constant=" << res0_phi.to_int()
                            << " slope=" << res1_phi.to_int() << " before division=" << resphi.to_int();

    edm::LogInfo("TPSAlgo") << "----- breakout of sigma eta : constant=" << res0_eta.to_int()
                            << " slope=" << res1_eta.to_int() << " before division=" << reseta.to_int();
  }
  return out;
}

propagation_t TPSAlgorithm::propagate(const ConvertedTTTrack& track, uint layer) const {
  //each layer has its own instance of the propagation with bit widths sized for that layer
  static constexpr auto propagateLayer = []<unsigned int... layers>(std::integer_sequence<unsigned int, layers...>) {
    return std::array<propagation_t (TPSAlgorithm::*)(const ConvertedTTTrack&) const, NTFLAYERS>{
        {&TPSAlgorithm::propagate<layers>...}};
  }(std::make_integer_sequence<unsigned int, NTFLAYERS>{});
  return (this->*propagateLayer[layer])(track);
}

ap_uint<BITSSIGMAETA + 1> TPSAlgorithm::deltaEta(const ap_int<BITSSTUBETA>& eta1,
                                                 const ap_int<BITSSTUBETA>& eta2) const {
  ap_fixed<BITSSIGMAETA + 2, BITSSIGMAETA + 2, AP_TRN_ZERO, AP_SAT_SYM> dEta = eta1 - eta2;
  if (dEta < 0)
    return ap_uint<BITSSIGMAETA + 1>(-dEta);
  else
    return ap_uint<BITSSIGMAETA + 1>(dEta);
}

ap_uint<BITSSIGMACOORD + 1> TPSAlgorithm::deltaCoord(const ap_int<BITSSTUBCOORD>& phi1,
                                                     const ap_int<BITSSTUBCOORD>& phi2) const {
  ap_int<BITSSTUBCOORD> dPhiRoll = phi1 - phi2;
  ap_ufixed<BITSSIGMACOORD + 1, BITSSIGMACOORD + 1, AP_TRN_ZERO, AP_SAT_SYM> dPhi;
  if (dPhiRoll < 0)
    dPhi = ap_ufixed<BITSSIGMACOORD + 1, BITSSIGMACOORD + 1, AP_TRN_ZERO, AP_SAT_SYM>(-dPhiRoll);
  else
    dPhi = ap_ufixed<BITSSIGMACOORD + 1, BITSSIGMACOORD + 1, AP_TRN_ZERO, AP_SAT_SYM>(dPhiRoll);

  return ap_uint<BITSSIGMACOORD + 1>(dPhi);
}

match_t TPSAlgorithm::match(const propagation_t prop, const l1t::MuonStubRef& stub, uint trackID) const {
  if (verbose_ == 1) {
    edm::LogInfo("TPSAlgo") << "Matching to coord=" << stub->coord1() << " eta=" << stub->eta1();

    stub->print();
  }
  //Matching of Coord
  ap_uint<1> coordMatched;
  ap_uint<BITSSIGMACOORD + 1> deltaCoord1 = deltaCoord(prop.coord, stub->coord1());
  if (deltaCoord1 <= prop.sigma_coord && (stub->quality() & 0x1)) {
    coordMatched = 1;
  } else {
    coordMatched = 0;
  }
  //probably not necessary to explicitly enforce - in the phib layers a barrel bending angle can only be compared to a barrel propagation and vice versa
  //leaving it in for now
  if (PHIBLAYERS[stub->tfLayer()] && (prop.is_barrel != stub->isBarrel()))
    coordMatched = 0;
  if (verbose_ == 1)
    edm::LogInfo("TPSAlgo") << "Coord matched=" << coordMatched.to_int() << " delta=" << deltaCoord1.to_int()
                            << " res=" << prop.sigma_coord.to_int();

  //Matching of Eta

  ap_uint<1> etaMatched;

  //if we have really bad quality[Barrel no eta]
  //increase the resolution
  ap_ufixed<BITSSIGMAETA, BITSSIGMAETA, AP_TRN_ZERO, AP_SAT_SYM> prop_sigma_eta;
  if ((stub->etaQuality() == 0) && stub->isBarrel())
    prop_sigma_eta = BARRELHALFWIDTHS[stub->tfLayer()]; //halfway across a wheel
  else
    prop_sigma_eta = prop.sigma_eta;

  ap_uint<BITSSIGMAETA + 1> deltaEta1 = deltaEta(prop.eta, stub->eta1());
  if (deltaEta1 <= prop_sigma_eta) //need to revisit this if etaQuality ever varies in the endcap
    etaMatched = 1;
  else
    etaMatched = 0;

  if (verbose_ == 1)
    edm::LogInfo("TPSAlgo") << "eta matched=" << etaMatched.to_int() << " delta=" << deltaEta1.to_int()
                            << " res=" << prop_sigma_eta.to_int();

  match_t out;
  //out.id = trackID; //dont think we ever use track ID in tps
  out.id = stub->address();

  //each stub now carries a single coordinate and eta, both have to be matched
  //barrel phib stubs are additionally required to come with their matched phi partner when the best matches are chosen
  out.valid = (coordMatched == 1 && etaMatched == 1) ? 1 : 0;
  if (out.valid == 0)
    out.quality = 0;
  else
    out.quality = 7 - deltaCoord1/4;

  if (verbose_ == 1)
    edm::LogInfo("TPSAlgo") << "GlobalMatchQuality = " << out.quality.to_int();
  out.stubRef = stub;
  return out;
}

match_t TPSAlgorithm::propagateAndMatch(const ConvertedTTTrack& track,
                                        const l1t::MuonStubRef& stub,
                                        uint trackID) const {
  propagation_t prop = propagate(track, stub->tfLayer());
  return match(prop, stub, trackID);
}

match_t TPSAlgorithm::getBest(const std::vector<match_t>& matches) const {
  match_t best = matches[0];
  for (const auto& m : matches) {
    if ((m.quality > best.quality) ||
        ((m.quality == best.quality) && (m.id > best.id)))  //implement well-ordered tie breaker
      best = m;
  }

  return best;
}

void TPSAlgorithm::matchingInfos(const std::vector<match_t>& matchInfo,
                                 PreTrackMatchedMuon& muon,
                                 ap_uint<BITSMATCHQUALITY>& quality) const {
  if (!matchInfo.empty()) {
    match_t b = getBest(matchInfo);
    if (b.valid != 0) {
      muon.addStub(b.stubRef, b.valid, b.quality);
      if (b.isGlobal)
        muon.addMuonRef(b.muRef);
      quality += b.quality + 25; //per layer contributions max at 32
    }
  }
}

PreTrackMatchedMuon TPSAlgorithm::processTrack(const ConvertedTTTrack& track,
                                               const l1t::MuonStubRefVector& stubs) const {
  std::array<std::vector<match_t>, NTFLAYERS> matchInfos;

  if (verbose_ == 1 && !stubs.empty()) {
    edm::LogInfo("TPSAlgo") << "-----------processing new track----------";
    track.print();
  }
  for (const auto& stub : stubs) {
    match_t m = propagateAndMatch(track, stub, 0);
    if (m.valid != 0) {
      matchInfos[stub->tfLayer()].push_back(m);
    }
  }

  ap_ufixed<6, 6, AP_TRN_ZERO, AP_SAT_SYM> ptPenalty = ap_ufixed<6, 6, AP_TRN_ZERO, AP_SAT_SYM>(track.pt() / 32);

  ap_uint<BITSMATCHQUALITY> quality = 0;
  PreTrackMatchedMuon muon(track.charge(), track.pt(), track.eta(), track.phi(), track.z0(), track.d0());

  for (uint layer = 0; layer < NTFLAYERS; ++layer) {
    std::vector<match_t> candidates;
    for (const auto& m : matchInfos[layer]) {
      //in principle bending angle matches should be gated on something like this, but maybe revisit for firmware
      if (isPhibStub(m.stubRef) && m.id != muon.stubID(layer - 1))
        continue;
      candidates.push_back(m);
    }
    matchingInfos(candidates, muon, quality);
  }

  muon.setOfflineQuantities(track.offline_pt(), track.offline_eta(), track.offline_phi());
  muon.setTrkPtr(track.trkPtr());

  ap_uint<8> etaAddr = muon.eta() < 0 ? ap_uint<8>(-muon.eta() / 256) : ap_uint<8>((muon.eta()) / 256);
  ap_uint<8> ptAddr = muon.pt() > 4095 ? ap_uint<8>(15) : ap_uint<8>(muon.pt() / 256);
  ap_uint<8> addr = ptAddr | (etaAddr << 4);
  ap_uint<8> qualityCut = lt_tpsID[addr];

  if (!muon.stubs().empty()) {  //change the ID for now
    muon.setValid(true);
    muon.setQuality(quality + ptPenalty);
  } else {
    muon.setValid(false);
    muon.setQuality(0);
    muon.resetGlobal();
  }
  if (verbose_ == 1)
    muon.print();

  if (verbose_ == 1 && !stubs.empty()) {  //patterns for HLS

    edm::LogInfo("TPSAlgo") << "TPS " << track.trkPtr()->phiSector() << std::flush;
    track.printWord();

    for (uint i = 0; i < 16; ++i) {
      if (stubs.size() > i) {
        edm::LogInfo("TPSAlgo") << "remember to implement printout of muon";
      } else {
        edm::LogInfo("TPSAlgo") << std::hex << std::setw(8) << 0 << std::flush;
        edm::LogInfo("TPSAlgo") << std::hex << std::setw(16) << 0x1ff000000000000 << std::flush;
        edm::LogInfo("TPSAlgo") << std::hex << std::setw(16) << 0x1ff000000000000 << std::flush;
        edm::LogInfo("TPSAlgo") << std::hex << std::setw(16) << 0x1ff000000000000 << std::flush;
        edm::LogInfo("TPSAlgo") << std::hex << std::setw(16) << 0x1ff000000000000 << std::flush;
        edm::LogInfo("TPSAlgo") << std::hex << std::setw(16) << 0x1ff000000000000 << std::flush;
      }
    }
    muon.printWord();
    edm::LogInfo("TPSAlgo") << std::endl;
  }

  //printouts
  if (verbose_ == 1) {
    edm::LogInfo("TPSAlgo") << "Input converted track: " << std::flush;
    //q, pt, phi, eta, z0, d0, quality
    edm::LogInfo("TPSAlgo") << "    "
                            << "q=" + to_string(ap_uint<1>(track.charge())) + ", "
                            << "pt=" + to_string(ap_uint<BITSPT>(track.pt())) + ", "
                            << "phi=" + to_string(ap_int<BITSPHI>(track.phi())) + ", "
                            << "eta=" + to_string(ap_int<BITSETA>(track.eta())) + ", "
                            << "z0=" + to_string(ap_int<BITSZ0>(track.z0())) + ", "
                            << "d0=" + to_string(ap_int<BITSD0>(track.d0())) + ", "
                            << "quality=" + to_string(ap_uint<1>(track.quality())) + ", " << "\n"
                            << std::flush;

    edm::LogInfo("TPSAlgo") << "Input stubs:" << std::flush;

    for (const auto& stub : stubs) {
      edm::LogInfo("TPSAlgo") << "    "
                              << "layer=" + to_string(stub->tfLayer()) + ", "
                              << "coord=" + to_string(stub->coord1()) + ", " << "eta=" + to_string(stub->eta1()) + ", "
                              << "quality=" + to_string(stub->quality()) + ", "
                              << "etaQuality=" + to_string(stub->etaQuality()) + ", "
                              << "id=" + to_string(stub->address()) + ", " << std::flush;
    }

    edm::LogInfo("TPSAlgo") << "End stubs\n" << std::flush;

    edm::LogInfo("TPSAlgo") << "Output PreTrackMatchedMuon: "
                            << "valid=" + to_string(muon.valid()) + ", " << "q=" + to_string(muon.charge()) + ", "
                            << "pt=" + to_string(muon.pt()) + ", " << "phi=" + to_string(muon.phi()) + ", "
                            << "eta=" + to_string(muon.eta()) + ", " << "z0=" + to_string(muon.z0()) + ", "
                            << "d0=" + to_string(muon.d0()) + ", "
                            << "isGlobalMuon=" + to_string(muon.isGlobalMuon()) + ", "
                            << "beta=" + to_string(muon.beta()) + ", " << "quality=" + to_string(muon.quality()) + ", "
                            << "\n"
                            << std::flush;

    edm::LogInfo("TPSAlgo") << "Output PreTrackMatchedMuon matched stubs:" << std::flush;

    for (const auto& stub : muon.stubs()) {
      match_t tempmatch = propagateAndMatch(track, stub, 0);  //want to verify details of match as well as stub
      edm::LogInfo("TPSAlgo") << "    "
                              << "layer=" + to_string(stub->tfLayer()) + ", "
                              << "coord=" + to_string(stub->coord1()) + ", " << "eta=" + to_string(stub->eta1()) + ", "
                              << "phiQuality=" + to_string(stub->quality()) + ", "
                              << "etaQuality=" + to_string(stub->etaQuality()) + ", "
                              << "id=" + to_string(stub->address()) + ", "
                              << "quality=" + to_string(tempmatch.quality) + ", "
                              << "valid=" + to_string(tempmatch.valid) + ", " << std::flush;
    }

    edm::LogInfo("TPSAlgo") << "End stubs\n\n" << std::flush;
  }

  return muon;
}

//duplicate L1 tracks of the same muon pick up the same stubs but differ slightly in their track parameters
//without a tolerance they tie in quality, neither is strictly better, and cleanMuon removes both
bool TPSAlgorithm::isDuplicate(const PreTrackMatchedMuon& mu, const PreTrackMatchedMuon& other) const {

  ap_uint<BITSPT> minPt; //need to do this with min of pt to have deterministic behavior for pairs just within the threshold
  bool ptLower = mu.pt() < other.pt();
  if (ptLower)
    minPt = mu.pt();
  else
    minPt = other.pt();
  ap_uint<BITSPT> ptTol = minPt >> DUPLICATEPTRELSHIFT;
  ap_int<BITSPT + 1> signeddPt = other.pt() - mu.pt();
  ap_uint<BITSPT> dPt;
  if (ptLower)
    dPt = signeddPt;
  else
    dPt = -signeddPt;
  bool ptDuplicate = dPt <= ptTol;

  //phi is periodic
  ap_int<BITSPHI> signeddPhi = mu.phi() - other.phi();
  ap_uint<BITSPHI> dPhi;
  if (signeddPhi > 0)
    dPhi = signeddPhi;
  else
    dPhi = -signeddPhi;
  bool phiDuplicate = dPhi <= DUPLICATEPHITOL;

  ap_int<BITSETA + 1> signeddEta = mu.eta() - other.eta();
  ap_uint<BITSETA> dEta;
  if (signeddEta > 0)
    dEta = signeddEta;
  else
    dEta = -signeddEta;
  bool etaDuplicate = dEta <= DUPLICATEETATOL;

  ap_int<BITSZ0 + 1> signeddZ0 = mu.z0() - other.z0();
  ap_uint<BITSZ0> dZ0;
  if (signeddZ0 > 0)
    dZ0 = signeddZ0;
  else
    dZ0 = -signeddZ0;
  bool z0Duplicate = dZ0 <= DUPLICATEZ0TOL;

  return ((mu.charge() == other.charge()) && ptDuplicate && phiDuplicate && etaDuplicate && z0Duplicate &&
          (mu.d0() == other.d0()) && (mu.beta() == other.beta()) && (mu.isGlobalMuon() == other.isGlobalMuon()) &&
          (mu.stubIDs() == other.stubIDs()));
}

ap_uint<NTFLAYERS> TPSAlgorithm::cleanMuon(const PreTrackMatchedMuon& mu,
                                           const PreTrackMatchedMuon& other,
                                           bool eq) const {
  ap_uint<NTFLAYERS> valid = 0;
  ap_uint<NTFLAYERS> overlap = 0;
  constexpr int bittest = 0xfff;  // 4095, corresponding to 11bits
  for (uint i = 0; i < NTFLAYERS; ++i) {
    if (mu.stubID(i) != bittest) {
      valid = valid | (1 << i);
      if (mu.stubID(i) == other.stubID(i))
        overlap = overlap | (1 << i);
    }
  }

  if (verbose_ == 1) {
    edm::LogInfo out("TPSAlgo");
    for (uint i = 0; i < NTFLAYERS; ++i)
      out << "source ID" << i << ": " << mu.stubID(i) << "\n";
    for (uint i = 0; i < NTFLAYERS; ++i)
      out << "other ID" << i << ": " << other.stubID(i) << "\n";
    out << "valid: " << valid << "\n"
        << "overlap: " << overlap << "\n"
        << std::endl;
  }

  if ((eq && (mu.quality() >= other.quality())) || ((!eq) && (mu.quality() > other.quality())))
    return valid;
  else
    return valid & (~overlap);
}

std::vector<PreTrackMatchedMuon> TPSAlgorithm::clean(const std::vector<PreTrackMatchedMuon>& muons) const {
  std::vector<PreTrackMatchedMuon> out;
  if (muons.empty())
    return out;
  if (verbose_ == 1) {
    edm::LogInfo("TPSAlgo") << "-----Cleaning Up Muons in the same Nonant";
    edm::LogInfo("TPSAlgo") << "Before:";
  }
  for (uint i = 0; i < muons.size(); ++i) {
    if (verbose_ == 1)
      muons[i].print();

    ap_uint<NTFLAYERS> mask = 0x3ff;
    for (uint j = 0; j < muons.size(); ++j) {
      if (i == j)
        continue;
      mask = mask & cleanMuon(muons[i], muons[j], false);
    }
    if (mask) {
      if (verbose_ == 1)
        edm::LogInfo("TPSAlgo") << "kept";
      out.push_back(muons[i]);
    } else {
      if (verbose_ == 1)
        edm::LogInfo("TPSAlgo") << "discarded";
    }
  }
  return out;
}
