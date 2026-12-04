#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLTrackMVA.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsSurface.h"

#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"

#include <nlohmann/json.hpp>

#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

using namespace smartpixels::brgbl;

int main(int argc, char** argv) {
  if (argc < 4) {
    std::cerr << "usage: brgblNanoClosure <nano.root> <payload manifest> <out.root> [events]\n"
                 "(a v2p6pre4 or later nano: its OT track columns are doubles)\n";
    return 2;
  }
  const long nEvents = argc > 4 ? std::stol(argv[4]) : -1;
  const auto start = std::chrono::steady_clock::now();
  const Payload payload(argv[2]);
  const std::chrono::duration<double> built = std::chrono::steady_clock::now() - start;
  const Chain chain(payload, true);
  const PayloadFiles files(argv[2]);
  std::unique_ptr<const mva::TrackMVAs> mvas;
  if (files.manifest().at("files").contains(files.prefix() + "mva_six.json"))
    mvas = std::make_unique<const mva::TrackMVAs>(files, *payload.model, true);

  TFile in(argv[1]);
  TTreeReader r("Events", &in);
  TTreeReaderValue<UInt_t> run(r, "run"), lumi(r, "luminosityBlock");
  TTreeReaderValue<ULong64_t> event(r, "event");
  TTreeReaderArray<double> rInv(r, "L1TTrack_rInv"), phi(r, "L1TTrack_phi"), tanL(r, "L1TTrack_tanL"),
      z0(r, "L1TTrack_z0"), d0(r, "L1TTrack_d0"), chi2XY(r, "L1TTrack_chi2XYRed"), chi2Z(r, "L1TTrack_chi2ZRed"),
      chi2Bend(r, "L1TTrack_chi2BendRed"), mva(r, "L1TTrack_trkMVA1");
  TTreeReaderArray<float> varRInv(r, "L1TTrack_cov_rInv_rInv"), varPhi(r, "L1TTrack_cov_phi_phi"),
      varTanL(r, "L1TTrack_cov_tanL_tanL"), varZ0(r, "L1TTrack_cov_z0_z0"), varD0(r, "L1TTrack_cov_d0_d0"),
      pt(r, "L1TTrack_pt");
  TTreeReaderArray<UChar_t> nStubs(r, "L1TTrack_nStubs");
  TTreeReaderArray<UInt_t> hitPattern(r, "L1TTrack_hitPattern");
  TTreeReaderArray<UChar_t> surface(r, "L1TSmartPixelsCluster_surface");
  TTreeReaderArray<float> cr(r, "L1TSmartPixelsCluster_globalR"), cphi(r, "L1TSmartPixelsCluster_globalPhi"),
      cz(r, "L1TSmartPixelsCluster_globalZ"), cdphi(r, "L1TSmartPixelsCluster_globalClusterPhi"),
      cdcot(r, "L1TSmartPixelsCluster_globalClusterCotTheta");

  TFile out(argv[3], "RECREATE");
  TTree tree("tracks", "BR-GBL core per track");
  UInt_t oRun, oLumi;
  ULong64_t oEvent;
  Int_t track, pairType, best, checked, entryNumber, entryPattern, entryLadder, addressRule, chosenPattern, fitSurfaces,
      fitPattern, nOuter1, nOuterProj;
  Float_t pairScore, chi2Step1, chi2Proj, chi2;
  UShort_t status;
  Int_t nwin[8], cross[8], outerChoice[8], innerTop[8], innerSecond[8], kept[8], flags[8], nskip[27];
  Long64_t chi2Word[27], cost[27];
  Float_t scoreTop[8], scoreSecond[8], fit[5], proj[5], removal[2], postU[8], postV[8], radii[6], cxxU[8], cxxV[8],
      fitVariance[5], correction[5];
  Double_t topU[8], topV[8], secondU[8], secondV[8];
  Int_t mvaWindow, mvaPassthrough;
  Float_t mvaClean, mvaLogSig[5], mvaStart[3], mvaKnots[13], mvaRaw[10], mvaCorr[5];
  std::vector<float> sixIn, corrIn;
  std::vector<int> s1Surf, s1C, s5Surf, s5C, prA, prB;
  std::vector<float> s1Score, s5Score, prScore;
  tree.Branch("run", &oRun);
  tree.Branch("lumi", &oLumi);
  tree.Branch("event", &oEvent);
  tree.Branch("track", &track);
  tree.Branch("status", &status);
  tree.Branch("pair_type", &pairType);
  tree.Branch("pair_score", &pairScore);
  tree.Branch("nwin", nwin, "nwin[8]/I");
  tree.Branch("cross", cross, "cross[8]/I");
  tree.Branch("outer_choice", outerChoice, "outer_choice[8]/I");
  tree.Branch("score_top", scoreTop, "score_top[8]/F");
  tree.Branch("score_second", scoreSecond, "score_second[8]/F");
  tree.Branch("st1_nouter", &nOuter1);
  tree.Branch("st1_chi2", &chi2Step1);
  tree.Branch("removal_chi2", removal, "removal_chi2[2]/F");
  tree.Branch("checked_surface", &checked);
  tree.Branch("proj_d", proj, "proj_d[5]/F");
  tree.Branch("proj_chi2", &chi2Proj);
  tree.Branch("proj_nouter", &nOuterProj);
  tree.Branch("inner_top", innerTop, "inner_top[8]/I");
  tree.Branch("inner_second", innerSecond, "inner_second[8]/I");
  tree.Branch("chosen_pattern", &chosenPattern);
  tree.Branch("fit_surfaces", &fitSurfaces);
  tree.Branch("entry_number", &entryNumber);
  tree.Branch("entry_pattern", &entryPattern);
  tree.Branch("entry_ladder", &entryLadder);
  tree.Branch("address_rule", &addressRule);
  tree.Branch("chi2_word", chi2Word, "chi2_word[27]/L");
  tree.Branch("cost", cost, "cost[27]/L");
  tree.Branch("nskip_all", nskip, "nskip_all[27]/I");
  tree.Branch("best", &best);
  tree.Branch("chi2", &chi2);
  tree.Branch("correction", correction, "correction[5]/F");
  tree.Branch("fit", fit, "fit[5]/F");
  tree.Branch("fit_pattern", &fitPattern);
  tree.Branch("kept_cidx", kept, "kept_cidx[8]/I");
  tree.Branch("flags", flags, "flags[8]/I");
  tree.Branch("post_u", postU, "post_u[8]/F");
  tree.Branch("post_v", postV, "post_v[8]/F");
  tree.Branch("cxx_u", cxxU, "cxx_u[8]/F");
  tree.Branch("cxx_v", cxxV, "cxx_v[8]/F");
  tree.Branch("variance", fitVariance, "variance[5]/F");
  tree.Branch("top_u", topU, "top_u[8]/D");
  tree.Branch("top_v", topV, "top_v[8]/D");
  tree.Branch("second_u", secondU, "second_u[8]/D");
  tree.Branch("second_v", secondV, "second_v[8]/D");
  tree.Branch("radii", radii, "radii[6]/F");
  tree.Branch("s1_surface", &s1Surf);
  tree.Branch("s1_cidx", &s1C);
  tree.Branch("s1_score", &s1Score);
  tree.Branch("s5_surface", &s5Surf);
  tree.Branch("s5_cidx", &s5C);
  tree.Branch("s5_score", &s5Score);
  tree.Branch("pr_a", &prA);
  tree.Branch("pr_b", &prB);
  tree.Branch("pr_score", &prScore);
  if (mvas) {
    tree.Branch("mva_window", &mvaWindow);
    tree.Branch("mva_passthrough", &mvaPassthrough);
    tree.Branch("mva_clean", &mvaClean);
    tree.Branch("mva_logsig", mvaLogSig, "mva_logsig[5]/F");
    tree.Branch("mva_start", mvaStart, "mva_start[3]/F");
    tree.Branch("mva_knots", mvaKnots, "mva_knots[13]/F");
    tree.Branch("mva_raw_corr", mvaRaw, "mva_raw_corr[10]/F");
    tree.Branch("mva_corr", mvaCorr, "mva_corr[5]/F");
    tree.Branch("six_inputs", &sixIn);
    tree.Branch("corr_inputs", &corrIn);
  }

  auto clusterIndex = [](const Candidate* c) { return c ? c->c->index : -1; };
  long ev = 0, nonFinite = 0;
  while (r.Next() && (nEvents < 0 || ev < nEvents)) {
    ++ev;
    ClusterStore store;
    for (size_t c = 0; c < surface.GetSize(); ++c) {
      const int s = smartpixels::surfaceIndex(surface[c]);
      if (s < 0)
        continue;
      store.add(s, cz[c], Cluster{cr[c], cphi[c], cz[c], cdphi[c], cdcot[c], int(c)});
    }
    store.finalize();
    for (size_t i = 0; i < pt.GetSize(); ++i) {
      Params variance{};
      variance[kRInv] = varRInv[i];
      variance[kPhi0] = varPhi[i];
      variance[kTanL] = varTanL[i];
      variance[kZ0] = varZ0[i];
      variance[kD0] = varD0[i];
      const OTTrack t = makeOTTrack({d0[i], z0[i], rInv[i], phi[i], tanL[i]},
                                    pt[i],
                                    variance,
                                    chi2XY[i],
                                    chi2Z[i],
                                    chi2Bend[i],
                                    nStubs[i],
                                    mva[i],
                                    hitPattern[i]);
      if (!t.finite) {
        ++nonFinite;
        continue;
      }
      const Windows w1 = chain.otWindows(t, store);
      const OuterStage outer = chain.rankOuter(t, w1);
      const Projection p = chain.project(t, outer);
      const Windows w5 = chain.innerWindows(t, p, store);
      const Rankings inner = chain.rankInner(t, p, w5);
      const FinalFit ff = chain.finalFit(t, outer, p, inner);
      const TrackResult res = chain.result(t, w1, outer, p, w5, inner, ff);
      oRun = *run;
      oLumi = *lumi;
      oEvent = *event;
      track = i;
      status = res.info.status;
      pairType = res.info.pairType;
      pairScore = res.info.pairScore;
      for (int s = 0; s < kNSurf; ++s) {
        const auto& si = res.surfaces[s];
        nwin[s] = si.windowCount;
        cross[s] = si.flags & smartpixels::brgblflag::kCrossed ? 1 : 0;
        outerChoice[s] = isOuter(s) ? clusterIndex(outer.kept[s].cluster) : -1;
        innerTop[s] = isOuter(s) ? -1 : clusterIndex(inner[s].best);
        innerSecond[s] = isOuter(s) ? -1 : clusterIndex(inner[s].second);
        scoreTop[s] = si.scoreTop;
        scoreSecond[s] = si.scoreSecond;
        kept[s] = si.clusterIndex;
        flags[s] = si.flags;
        const Candidate* top = isOuter(s) ? outer.kept[s].cluster : inner[s].best;
        const Candidate* second = isOuter(s) ? nullptr : inner[s].second;
        topU[s] = top ? top->otU : -999.;
        topV[s] = top ? top->otDz : -999.;
        secondU[s] = second ? second->otU : -999.;
        secondV[s] = second ? second->otDz : -999.;
        postU[s] = si.postU;
        postV[s] = si.postV;
        cxxU[s] = si.cxxU;
        cxxV[s] = si.cxxV;
      }
      nOuter1 = res.info.nOuterStep1;
      chi2Step1 = res.info.chi2Step1;
      removal[0] = p.removalChi2[0];
      removal[1] = p.removalChi2[1];
      checked = p.checkedSurface;
      for (int k = 0; k < kNPar; ++k) {
        proj[k] = res.info.stepCorrection[k];
        fit[k] = res.fit[k];
        fitVariance[k] = res.info.variance[k];
        correction[k] = ff.correction(k);
      }
      chi2Proj = res.info.chi2Projection;
      nOuterProj = res.info.nOuterProjection;
      for (int k = 0; k < kNCombinations; ++k) {
        cost[k] = ff.cost[k];
        chi2Word[k] = ff.chi2[k];
        nskip[k] = ff.skips[k];
      }
      best = res.info.keptCombination;
      chi2 = res.info.chi2;
      chosenPattern = ff.chosenPattern;
      fitSurfaces = ff.fitSurfaces;
      fitPattern = res.info.fitPattern;
      entryNumber = res.info.entryNumber;
      entryPattern = res.info.entryPattern;
      entryLadder = res.info.entryLadder;
      addressRule = res.info.addressRule;
      for (int k = 0; k < kNRadii; ++k)
        radii[k] = res.info.radii[k];
      s1Surf.clear();
      s1C.clear();
      s1Score.clear();
      s5Surf.clear();
      s5C.clear();
      s5Score.clear();
      for (int s = 0; s < kNSurf; ++s) {
        const auto& scores1 = outer.rankings[s].scores;
        for (size_t k = 0; k < w1[s].slots.size(); ++k) {
          s1Surf.push_back(s);
          s1C.push_back(w1[s].slots[k].c->index);
          s1Score.push_back(k < scores1.size() ? scores1[k] : -1.f);
        }
        for (size_t k = 0; k < w5[s].slots.size(); ++k) {
          s5Surf.push_back(s);
          s5C.push_back(w5[s].slots[k].c->index);
          s5Score.push_back(inner[s].scores[k]);
        }
      }
      prA.clear();
      prB.clear();
      prScore.clear();
      for (const auto& row : outer.pairs) {
        prA.push_back(row.members[0] >= 0 ? w1[kID3].slots[row.members[0]].c->index : row.members[0]);
        prB.push_back(row.members[1] >= 0 ? w1[kID4].slots[row.members[1]].c->index : row.members[1]);
        prScore.push_back(row.score);
      }
      if (mvas) {
        mva::TrackView v;
        v.ot = t;
        v.fit = res.fit;
        v.info = &res.info;
        v.surfaces = res.surfaces.data();
        const int window = mvas->window(v);
        const mva::Quantities q = mvas->quantities(v);
        const auto x6 = mvas->sixInputs(q);
        const mva::SixOutputs six = mvas->six(x6, q, window, res.info.radii[0]);
        const mva::CorrectionOutputs corr = mvas->corrections(q, window);
        mvaWindow = window;
        mvaPassthrough = res.info.fitPattern == 0;
        mvaClean = mvas->clean(x6, window, mvaPassthrough);
        for (int k = 0; k < 5; ++k) {
          mvaLogSig[k] = six.logSigma[k];
          mvaCorr[k] = corr.correction(k);
        }
        for (int k = 0; k < 3; ++k)
          mvaStart[k] = six.start[k];
        for (size_t k = 0; k < 13 && k < six.knots.size(); ++k)
          mvaKnots[k] = six.knots[k];
        for (size_t k = 0; k < 10 && k < corr.raw.size(); ++k)
          mvaRaw[k] = corr.raw[k];
        const auto xc = mvas->correctionInputs(q);
        sixIn.assign(x6.begin(), x6.end());
        corrIn.assign(xc.begin(), xc.end());
      }
      tree.Fill();
    }
  }
  tree.Write();
  std::cout << ev << " events, " << tree.GetEntries() << " tracks; " << payload.finalTable->size()
            << " final-fit entries, " << payload.step1Table->size() << " step-1 keys (" << payload.step1Table->invalid()
            << " invalid); " << nonFinite << " tracks with a non-finite field left out; payload built in "
            << built.count() << " s\n";
  return 0;
}
