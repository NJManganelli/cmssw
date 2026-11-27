# BR-GBL sidecar and MVA records

`interface/SmartPixelsBRGBLSidecar.h`; dictionaries in `src/classes_def.xml` (ClassVersion 3).

`smartpixels::BRGBLSidecar` holds `trackInfo` (one `BRGBLTrackInfo` per BR-GBL track, in the track collection's order)
and `surfaceInfo` (eight `BRGBLSurfaceInfo` per track: IL1, IL2, IL3, IL4, ID1, ID2, ID3, ID4). Float sentinels are
-999 unless stated; integers default to 0 except the indices. Every five-parameter array is in the order of the
`Par` enum (`interface/SmartPixelsBRGBLHelix.h`): d0, z0, 1/R, phi0, tanL.

## BRGBLTrackInfo

| field | meaning |
|---|---|
| `status` | bits: 0 fit performed, 1 outer check fired, 2 a coefficient set made on the fly, 3 a window with more clusters than slots, 4 a read width exceeded, 5 an invalid coefficient set avoided (see below) |
| `nOuterStep1`, `nOuterProjection` | outer clusters in the step-1 fit and in the projection after the outer check |
| `chi2Step1`, `chi2Projection` | their chi2; -1 without outer clusters |
| `chi2`, `nCoordinates` | chi2 of the kept combination and the number of fitted coordinates (2 per cluster) |
| `attachedPattern`, `crossedPattern` | bits IL1 ... ID4: cluster used; surface crossed |
| `z0Class` | z0 class of the kept set, -1 without a disc cluster |
| `setEtaBin`, `setPtBin`, `setCode` | the kept set's key; `setCode` = ladder bits + 16 x (z0 class + 1) |
| `setNumber` | the kept set's position in the payload's reachable list; -1 for none or a set made on the fly |
| `keptCombination`, `skipsByChoice` | the kept combination (0-26; -1 when none is available) and the surfaces it leaves empty |
| `pairType`, `pairScore` | first crossed outer surface 0 barrel, 1 disc, -1 none; the best disc pair's score |
| `stepCorrection[5]` | projection minus OT track |
| `setCovDiagonal[5]` | the kept set's model variances |
| `radii[6]` | the fitted helix's crossing radii of the crossed surfaces, inward first |

A coefficient set is invalid when its P is not positive definite or, for a final set, a model variance is not
positive; the check is made for every set when it is created (training-track sets, sets made at construction or on
the fly). An invalid set is never used: with an invalid step-1 set there is no step-1 fit (no outer cluster in it,
chi2 -1, the projection is the OT track); a combination is unavailable when its base fit's set is invalid, or when
the set of its own pattern after the skips is invalid (looked up only for a combination that would otherwise win);
with no combination available the track keeps the OT parameters without a fit. Each case sets status bit 5. The track
producer lists the invalid sets of the payload at construction.

## BRGBLSurfaceInfo

| field | meaning |
|---|---|
| `flags` | bits: 0 crossed, 1 used, 2 left empty by the price rule, 3 window over its slots, 4 read width exceeded |
| `choice` | `brgblchoice`: 0 none, 1 top, 2 second |
| `windowCount` | clusters in the window (before the read width) |
| `clusterIndex` | the kept cluster's index in the cluster table, -1 none |
| `scoreTop`, `scoreSecond` | top and second scores; a disc member chosen by the pair ranker carries 1 |
| `u`, `v`, `r`, `z` | the kept cluster against the OT helix: r dphi and the z difference at its radius; its r and z |
| `dCotTheta`, `dPhi` | the kept cluster's direction against the fitted track |
| `postU`, `postV` | linearized post-fit residuals |
| `cxxU`, `cxxV` | the kept set's Cov(x, x) diagonal for the cluster's coordinates |

## BRGBLTrackMVA (`std::vector<smartpixels::BRGBLTrackMVA>`, one per track)

| field | meaning |
|---|---|
| `valid` | bits: 0 six-output network, 1 corrections, 2 word; 0 for a set listed as MVA-absent |
| `window` | `brgblwindow`: 0 prompt (|fit d0| at most the payload's window, 0.02 cm), 1 displaced |
| `clean` | clean-track logit |
| `logSigma[5]` | predicted log widths |
| `start[3]` | logits of a production radius beyond 0.01 cm, 0.1 cm and the first crossing (-999 without one) |
| `correction[5]` | added to the fit |
| `word[3]` | the 192-bit output word |
