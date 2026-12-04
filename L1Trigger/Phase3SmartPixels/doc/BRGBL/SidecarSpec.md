# BR-GBL sidecar and MVA records

`interface/SmartPixelsBRGBLSidecar.h`; dictionaries in `src/classes_def.xml` (`BRGBLTrackInfo` ClassVersion 5, the
others 3).

`smartpixels::BRGBLSidecar` holds `trackInfo` (one `BRGBLTrackInfo` per BR-GBL track, in the track collection's order)
and `surfaceInfo` (eight `BRGBLSurfaceInfo` per track: IL1, IL2, IL3, IL4, ID1, ID2, ID3, ID4). Float sentinels are
-999 unless stated; integers default to 0 except the indices. Every five-parameter array is in the order of the
`Par` enum (`interface/SmartPixelsBRGBLHelix.h`): d0, z0, 1/R, phi0, tanL.

## BRGBLTrackInfo

| field | meaning |
|---|---|
| `status` | bits: 0 fit performed (a fitted cluster), 1 outer check fired, 2 step 1 on its first surface alone (the pair's entry invalid), 3 a window with more clusters than slots, 4 a read width exceeded, 5 no step-1 fit or no combination available (an invalid step-1 entry, or no cluster for the fit), 6 the kept combination at the maximum cost, 7 a fitted parameter saturated at the output range, 8 a word of the other-ladder move saturated, 9 a cluster the OT helix does not reach removed, 10 a non-finite parameter, pT or ranking input (the track passes through; its variances are the prior's at |eta| 0 and pT 2 GeV; a track with 1/R exactly 0, which the track word cannot hold, has an infinite pT and passes through too) |
| `nOuterStep1`, `nOuterProjection` | outer clusters in the step-1 fit and in the projection after the outer check |
| `chi2Step1`, `chi2Projection` | their chi2; -1 without outer clusters |
| `chi2`, `nCoordinates` | the kept combination's chi2 word (in units of 1, a multiple of 2^-10; -999 without a combination) and the number of fitted coordinates (2 per fitted cluster) |
| `attachedPattern`, `fitPattern`, `fitLadder` | bits IL1 ... ID4: cluster attached (in the fit or not); cluster in the fit; bits IL1 ... IL4: fitted cluster on the outer ladder |
| `crossedPattern` | bits IL1 ... ID4: surface crossed |
| `entryNumber`, `entryPattern` | the final-fit entry read (its position in the payload's bank, -1 none) and its surfaces |
| `entryEtaBin`, `entryPtBin`, `entryZ0Class`, `entryLadder` | the entry's key: |eta| bin, pT bin, z0 class (-1 for a pattern without a disc), ladder bits |
| `addressRule` | the address-table rule that gave the entry: 0 the pattern itself, 1 a containing pattern of the place, 2 a containing pattern of a neighbouring place, 3 the pattern sharing the most surfaces; -1 without a cluster |
| `keptCombination`, `skipsByChoice` | the kept combination (0-26; -1 when none is available) and the clusters it leaves out by choice |
| `pairType`, `pairScore` | first crossed outer surface 0 barrel, 1 disc, -1 none; the best disc pair's score |
| `stepCorrection[5]` | projection minus OT track |
| `variance[5]` | the five variances of the stored fit the kept combination used; without a fitted cluster the prior's at the track's |eta| and pT, in the same stored format; the helix covariance is their diagonal, except for a passed-through track (bit 10), whose TTTrack keeps the OT covariance |
| `radii[6]` | the fitted helix's crossing radii of the crossed surfaces, inward first |
| `rereferenceKept` | bits IL1 ... ID4: a used cluster the fitted helix does not reach (exact arc length only): in the global angle form its phi-direction residual stays the one against the reference helix (the polar residual is re-referenced to the fit as for every cluster); in the sensor frame both slopes stay |
| `rangeClipped` | bits 0-3: the fitted \|d0\|, \|z0\|, \|1/R\|, \|tan lambda\| at the output range (status bit 7 is \|fit before the clamp\| above the range: the two differ only at exact equality, and for a NaN fit, which sets bit 7 but no rangeClipped bit) |

A stored entry is invalid when its P is not positive definite or a variance is not positive. The payload is refused
when the address table sends any address to an invalid entry, a missing one or another key's. With an invalid step-1
entry for two outer clusters, step 1 takes the first of them alone (bit 2); with that invalid too there is no step-1
fit (no outer cluster in it, chi2 -1, the projection is the OT track). A track with no cluster for the fit keeps the
OT parameters without a combination (bit 5).

## BRGBLSurfaceInfo

| field | meaning |
|---|---|
| `flags` | bits: 0 crossed, 1 cluster attached, 2 left out by choice in the kept combination, 3 window over its slots, 4 read width exceeded, 5 the attached cluster is in the fit, 6 the fitted second candidate's differences moved to the entry's ladder radius, 7 a cluster the OT helix does not reach removed here |
| `choice` | `brgblchoice`: 0 none, 1 top, 2 second |
| `windowCount` | clusters in the window (before the read width and the reach rule) |
| `clusterIndex` | the attached cluster's index in the cluster table, -1 none |
| `scoreTop`, `scoreSecond` | top and second scores; a disc member chosen by the pair ranker carries 1 |
| `u`, `v`, `r`, `z` | the attached cluster against the OT helix: r dphi and the z difference at its radius (not moved; with the step-1 d0 as the final fit's reference, a cluster of the kept combination carries the z difference moved to it); its r and z |
| `dCotTheta`, `dPhi` | the attached cluster's direction against the fitted track |
| `postU`, `postV` | linearized post-fit residuals |
| `cxxU`, `cxxV` | the Cov(x, x) diagonal: the entry's for a fitted cluster, the measurement variance for one outside the fit |

## BRGBLTrackMVA (`std::vector<smartpixels::BRGBLTrackMVA>`, one per track)

| field | meaning |
|---|---|
| `valid` | bits: 0 six-output network, 1 corrections, 2 word, 3 the clean logit from the passthrough tree; 0 for a set listed as MVA-absent |
| `window` | `brgblwindow`: 0 prompt (|fit d0| at most the payload's window, 0.02 cm), 1 displaced |
| `clean` | clean-track logit: the main clean trees of the window, or the passthrough tree without a fitted cluster |
| `logSigma[5]` | predicted log widths |
| `start[3]` | logits of a production radius beyond 0.01 cm, 0.1 cm and the first crossing (-999 without one) |
| `correction[5]` | added to the fit |
| `word[3]` | the 192-bit output word |
