// Link table with one entry per (jet, constituent) pair of the L1 PF jets and, optionally, an extension of the
// candidate table with the index of the first jet holding each candidate and of its track.
// The indices are valid when the referenced tables use the same collections with no cut.
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DataFormats/Common/interface/View.h"
#include "DataFormats/L1TParticleFlow/interface/PFCandidate.h"
#include "DataFormats/L1TParticleFlow/interface/PFJet.h"
#include "DataFormats/L1TParticleFlow/interface/PFTrack.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"

class L1JetCandLinkTableProducer : public edm::stream::EDProducer<> {
public:
  explicit L1JetCandLinkTableProducer(const edm::ParameterSet& cfg)
      : jetsToken_(consumes<edm::View<l1t::PFJet>>(cfg.getParameter<edm::InputTag>("jets"))),
        candsToken_(consumes<l1t::PFCandidateCollection>(cfg.getParameter<edm::InputTag>("cands"))),
        linkTableName_(cfg.getParameter<std::string>("linkTableName")),
        candTableName_(cfg.getParameter<std::string>("candTableName")),
        jetTableName_(cfg.getParameter<std::string>("jetTableName")),
        trackTableName_(cfg.getParameter<std::string>("trackTableName")),
        maxConstituentsTagger_(cfg.getParameter<uint32_t>("maxConstituentsTagger")),
        writeCandExtension_(cfg.getParameter<bool>("writeCandExtension")) {
    if (!trackTableName_.empty())
      tracksToken_ = consumes<std::vector<l1t::PFTrack::L1TTTrackType>>(cfg.getParameter<edm::InputTag>("tracks"));
    produces<nanoaod::FlatTable>("link");
    if (writeCandExtension_) {
      produces<nanoaod::FlatTable>("cands");
    }
  }

  void produce(edm::Event& iEvent, const edm::EventSetup&) override {
    const auto& jets = iEvent.get(jetsToken_);
    auto candsHandle = iEvent.getHandle(candsToken_);

    std::vector<int32_t> linkJetIdx, linkCandIdx;
    std::vector<int16_t> linkSlot;
    std::vector<bool> linkInTagger;

    const size_t nCands = candsHandle.isValid() ? candsHandle->size() : 0;
    std::vector<int32_t> candJetIdx(nCands, -1);

    // -2: the candidate collection is unavailable in this event; -1: this constituent does not resolve into it
    const bool candsProductAvailable = candsHandle.isValid();

    for (size_t ijet = 0; ijet < jets.size(); ++ijet) {
      const auto& constituents = jets[ijet].constituents();
      for (size_t islot = 0; islot < constituents.size(); ++islot) {
        const auto& ptr = constituents[islot];
        int32_t candIdx = candsProductAvailable ? -1 : -2;
        if (candsProductAvailable && ptr.isNonnull() && ptr.id() == candsHandle.id()) {
          candIdx = ptr.key();
          if (candJetIdx[ptr.key()] < 0) {
            candJetIdx[ptr.key()] = ijet;
          }
        }
        linkJetIdx.push_back(ijet);
        linkCandIdx.push_back(candIdx);
        linkSlot.push_back(islot);
        linkInTagger.push_back(islot < maxConstituentsTagger_);
      }
    }

    auto linkTable = std::make_unique<nanoaod::FlatTable>(linkJetIdx.size(), linkTableName_, false, false);
    linkTable->addColumn<int32_t>("jetIdx", linkJetIdx, "index of the jet in the " + jetTableName_ + " table");
    linkTable->addColumn<int32_t>(
        "candIdx", linkCandIdx,
        "index of the constituent in the " + candTableName_ +
            " table (-1 if this constituent does not resolve; -2 if the " + candTableName_ +
            " collection is unavailable in this event)");
    linkTable->addColumn<int16_t>(
        "slot", linkSlot, "position in the stored constituent list (order consumed by the jet tagger)");
    linkTable->addColumn<bool>(
        "inTagger", linkInTagger, "constituent is within the tagger window of the first N constituents");
    linkTable->setDoc("Association between " + jetTableName_ + " jets and their " + candTableName_ + " constituents");
    iEvent.put(std::move(linkTable), "link");

    if (writeCandExtension_) {
      auto candTable = std::make_unique<nanoaod::FlatTable>(nCands, candTableName_, false, true);
      candTable->addColumn<int32_t>(
          "jetIdx", candJetIdx, "index of the first " + jetTableName_ + " jet clustering this candidate (-1 if none)");
      if (!trackTableName_.empty())
        candTable->addColumn<int32_t>(
            "l1TrackIdx",
            candTrackIdx(iEvent, candsHandle),
            "index of the underlying track in the " + trackTableName_ +
                " table (-1 if this candidate has no resolvable track; -2 if the track/PFTrack product is unavailable)");
      iEvent.put(std::move(candTable), "cands");
    }
  }

  std::vector<int32_t> candTrackIdx(const edm::Event& iEvent,
                                    const edm::Handle<l1t::PFCandidateCollection>& candsHandle) const {
    const auto tracksHandle = iEvent.getHandle(tracksToken_);
    const size_t nCands = candsHandle.isValid() ? candsHandle->size() : 0;
    // -2: the PFTrack or TTTrack product is unavailable in this event; -1: this candidate has no resolvable track.
    // One dangling PFTrack reference means the PFTrack product is missing.
    bool pfTrackProductAvailable = true;
    if (candsHandle.isValid()) {
      for (size_t icand = 0; icand < nCands; ++icand) {
        const auto& trkRef = (*candsHandle)[icand].pfTrack();
        if (trkRef.isNonnull() && !trkRef.isAvailable()) {
          pfTrackProductAvailable = false;
          break;
        }
      }
    }
    const bool trackLinkResolvable = candsHandle.isValid() && tracksHandle.isValid() && pfTrackProductAvailable;

    std::vector<int32_t> trackIdx(nCands, trackLinkResolvable ? -1 : -2);
    if (trackLinkResolvable) {
      for (size_t icand = 0; icand < nCands; ++icand) {
        const auto& trkRef = (*candsHandle)[icand].pfTrack();
        if (trkRef.isNonnull() && trkRef.isAvailable()) {
          const auto& ttRef = trkRef->track();
          if (ttRef.isNonnull() && ttRef.id() == tracksHandle.id()) {
            trackIdx[icand] = ttRef.key();
          }
        }
      }
    }
    return trackIdx;
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("jets", edm::InputTag("l1tSC4NGJetProducer", "l1tSC4NGJets"));
    desc.add<edm::InputTag>("cands", edm::InputTag("l1tLayer2Deregionizer", "Puppi"));
    desc.add<edm::InputTag>("tracks", edm::InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"));
    desc.add<std::string>("linkTableName", "L1SC4NGJetCands");
    desc.add<std::string>("candTableName", "L1PuppiCand");
    desc.add<std::string>("jetTableName", "L1puppiJetSC4NG");
    desc.add<std::string>("trackTableName", "L1TTrack")
        ->setComment("track table l1TrackIdx indexes; empty = no l1TrackIdx column (the track table is not in the nano)");
    desc.add<uint32_t>("maxConstituentsTagger", 16);
    desc.add<bool>("writeCandExtension", true);
    descriptions.addWithDefaultLabel(desc);
  }

private:
  const edm::EDGetTokenT<edm::View<l1t::PFJet>> jetsToken_;
  const edm::EDGetTokenT<l1t::PFCandidateCollection> candsToken_;
  edm::EDGetTokenT<std::vector<l1t::PFTrack::L1TTTrackType>> tracksToken_;
  const std::string linkTableName_;
  const std::string candTableName_;
  const std::string jetTableName_;
  const std::string trackTableName_;
  const uint32_t maxConstituentsTagger_;
  const bool writeCandExtension_;
};

DEFINE_FWK_MODULE(L1JetCandLinkTableProducer);
