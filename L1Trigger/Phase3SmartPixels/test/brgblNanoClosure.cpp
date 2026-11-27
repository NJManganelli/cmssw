// Runs the BR-GBL core on the OT tracks and clusters of a nano file and writes every stage per track, for the
// comparison with the Python reference's per-stage dump.
//   brgblNanoClosure <nano.root> <payload manifest> <out.root> [events]

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLTrackMVA.h"

#include "TFile.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"

#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

using namespace smartpixels::brgbl;

int main(int argc, char** argv) {
  if (argc < 4) {
    std::cerr << "usage: brgblNanoClosure <nano.root> <payload manifest> <out.root> [events]\n";
    return 2;
  }
  const long nEvents = argc > 4 ? std::stol(argv[4]) : -1;
  const Payload payload(argv[2]);
  const Chain chain(payload, true);
  const PayloadFiles files(argv[2]);
  std::unique_ptr<const mva::TrackMVAs> mvas;
  if (files.manifest().at("files").contains(files.prefix() + "mva_six.json"))
    mvas = std::make_unique<const mva::TrackMVAs>(files, true);

  TFile in(argv[1]);
  TTreeReader r("Events", &in);
  TTreeReaderValue<UInt_t> run(r, "run"), lumi(r, "luminosityBlock");
  TTreeReaderValue<ULong64_t> event(r, "event");
  const std::vector<std::string> otNames{"rInv", "phi", "tanL", "z0", "d0", "cov_rInv_rInv", "cov_phi_phi",
                                         "cov_tanL_tanL", "cov_z0_z0", "cov_d0_d0", "chi2XYRed", "chi2ZRed",
                                         "chi2BendRed"};
  std::vector<std::unique_ptr<TTreeReaderArray<float>>> ot;
  for (const auto& n : otNames)
    ot.emplace_back(std::make_unique<TTreeReaderArray<float>>(r, ("L1TTrack_" + n).c_str()));
  TTreeReaderArray<float> pt(r, "L1TTrack_pt"), mva(r, "L1TTrack_trkMVA1");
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
  Int_t track, pairType, best, checked, setNumber, setCode, nOuter1, nOuterProj;
  Float_t pairScore, chi2Step1, chi2Proj, chi2;
  UShort_t status;
  Int_t nwin[8], cross[8], outerChoice[8], innerTop[8], innerSecond[8], kept[8], nskip[27];
  Float_t scoreTop[8], scoreSecond[8], fit[5], proj[5], removal[2], postU[8], postV[8], cost[27], chi2All[27],
      radii[6];
  Int_t mvaWindow;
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
  tree.Branch("cost", cost, "cost[27]/F");
  tree.Branch("chi2_all", chi2All, "chi2_all[27]/F");
  tree.Branch("nskip_all", nskip, "nskip_all[27]/I");
  tree.Branch("best", &best);
  tree.Branch("chi2", &chi2);
  tree.Branch("fit", fit, "fit[5]/F");
  tree.Branch("kept_cidx", kept, "kept_cidx[8]/I");
  tree.Branch("post_u", postU, "post_u[8]/F");
  tree.Branch("post_v", postV, "post_v[8]/F");
  tree.Branch("set_number", &setNumber);
  tree.Branch("set_code", &setCode);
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
    tree.Branch("mva_clean", &mvaClean);
    tree.Branch("mva_logsig", mvaLogSig, "mva_logsig[5]/F");
    tree.Branch("mva_start", mvaStart, "mva_start[3]/F");
    tree.Branch("mva_knots", mvaKnots, "mva_knots[13]/F");
    tree.Branch("mva_raw_corr", mvaRaw, "mva_raw_corr[10]/F");
    tree.Branch("mva_corr", mvaCorr, "mva_corr[5]/F");
    tree.Branch("six_inputs", &sixIn);
    tree.Branch("corr_inputs", &corrIn);
  }

  long ev = 0;
  while (r.Next() && (nEvents < 0 || ev < nEvents)) {
    ++ev;
    ClusterStore store;
    for (size_t c = 0; c < surface.GetSize(); ++c) {
      const unsigned code = surface[c];
      const int s = code >= 1 && code <= 4 ? int(code) - 1 : (code >= 11 && code <= 14 ? int(code) - 7 : -1);
      if (s < 0)
        continue;
      store.add(s, cz[c], Cluster{cr[c], cphi[c], cz[c], cdphi[c], cdcot[c], int(c)});
    }
    store.finalize();
    for (size_t i = 0; i < pt.GetSize(); ++i) {
      OTTrack t;
      const auto v = [&](int k) { return double((*ot[k])[i]); };
      t.p = {v(4), v(3), v(0), v(1), v(2)};
      t.pt = pt[i];
      t.eta = std::asinh(v(2));
      for (int k = 0; k < 13; ++k)
        t.inputs[k] = (*ot[k])[i];
      t.inputs[13] = nStubs[i];
      t.inputs[14] = mva[i];
      for (int b = 0; b < 7; ++b)
        t.inputs[15 + b] = (hitPattern[i] >> b) & 1;
      Trace tr;
      const TrackResult res = chain.run(t, store, &tr);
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
        outerChoice[s] = tr.outerChoice[s];
        innerTop[s] = tr.innerTop[s];
        innerSecond[s] = tr.innerSecond[s];
        scoreTop[s] = si.scoreTop;
        scoreSecond[s] = si.scoreSecond;
        kept[s] = si.clusterIndex;
        postU[s] = si.postU;
        postV[s] = si.postV;
      }
      nOuter1 = res.info.nOuterStep1;
      chi2Step1 = res.info.chi2Step1;
      removal[0] = tr.removalChi2[0];
      removal[1] = tr.removalChi2[1];
      checked = tr.checkedSurface;
      for (int k = 0; k < kNPar; ++k) {
        proj[k] = res.info.stepCorrection[k];
        fit[k] = res.fit[k];
      }
      chi2Proj = res.info.chi2Projection;
      nOuterProj = res.info.nOuterProjection;
      for (int k = 0; k < 27; ++k) {
        cost[k] = tr.cost[k];
        chi2All[k] = tr.chi2[k];
        nskip[k] = tr.skips[k];
      }
      best = res.info.keptCombination;
      chi2 = res.info.chi2;
      setNumber = res.info.setNumber;
      setCode = res.info.setCode;
      for (int k = 0; k < kNRadii; ++k)
        radii[k] = res.info.radii[k];
      s1Surf.clear();
      s1C.clear();
      s1Score.clear();
      s5Surf.clear();
      s5C.clear();
      s5Score.clear();
      for (int s = 0; s < kNSurf; ++s) {
        for (size_t k = 0; k < tr.slots1[s].size(); ++k) {
          s1Surf.push_back(s);
          s1C.push_back(tr.slots1[s][k]);
          s1Score.push_back(k < tr.scores1[s].size() ? tr.scores1[s][k] : -1.f);
        }
        for (size_t k = 0; k < tr.slots5[s].size(); ++k) {
          s5Surf.push_back(s);
          s5C.push_back(tr.slots5[s][k]);
          s5Score.push_back(tr.scores5[s][k]);
        }
      }
      prA.clear();
      prB.clear();
      prScore = tr.pairScores;
      for (const auto& m : tr.pairMembers) {
        prA.push_back(m[0]);
        prB.push_back(m[1]);
      }
      if (mvas) {
        mva::TrackView v;
        v.ot = t.p;
        v.fit = res.fit;
        v.otPt = t.pt;
        v.otEta = t.eta;
        v.otInputs = t.inputs;
        v.otHitPattern = hitPattern[i];
        v.info = &res.info;
        v.surfaces = res.surfaces.data();
        const auto m = mvas->evaluate(v);
        mvaWindow = m.window;
        mvaClean = m.clean;
        for (int k = 0; k < 5; ++k) {
          mvaLogSig[k] = m.logSigma[k];
          mvaCorr[k] = m.correction(k);
        }
        for (int k = 0; k < 3; ++k)
          mvaStart[k] = m.start[k];
        for (int k = 0; k < 13; ++k)
          mvaKnots[k] = m.knots[k];
        for (int k = 0; k < 10; ++k)
          mvaRaw[k] = m.rawCorrections[k];
        const auto a6 = mvas->sixInputs(v), ac = mvas->correctionInputs(v);
        sixIn.assign(a6.begin(), a6.end());
        corrIn.assign(ac.begin(), ac.end());
      }
      tree.Fill();
    }
  }
  tree.Write();
  std::cout << ev << " events, " << tree.GetEntries() << " tracks; coefficient sets made on the fly: final "
            << payload.finalTable->misses() << ", step 1 " << payload.step1Table->misses() << "\n";
  return 0;
}
