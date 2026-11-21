# Payload set v2: the refit tables with the two AAII / IAAI skip-price entries

v2 is payload set v1 with two entries of the skip price (the two-layer hit choice's price for skipping a surface) fitted
on the detector scenarios that use them: barrel layer 2 visited first (AAII; code 2, first visit) and barrel layer 3
visited first by a disc-going track (IAAI; code 103, first visit). v1 resolves both by its fallback chain (the layer's
later-visit pool); every other entry, and every other file, is byte-identical to v1.

| export (UTC) | exporter (ngtagger-train) | skip_price.json sha256 | md5 | content |
|---|---|---|---|---|
| 2026-11-21T16:46:59Z | twolayer-heads d559811 (spec a710b04) | e7f96f958e2d2c0033ad5a8423aec4faa9d667ea7c7716f95c24495efbe67b1d | 386a5fe9a5ae3bb1d8972c3e425d21bb | skip_price, skip_price_level |

- The two entries: the C1b recipe (99 % gate cut of own primary hits, the C1b cut pass) on AAII and IAAI, canon TTbar
  fit files 1, 2, 3, 5, 7-10 of the two-layer production; 68,843 (code 2) and 10,758 (code 103) values. Checked on the
  known-good file 4 and the gate file 6 with C1b's coverage judgement: pass, no MATERIAL, no MINOR.
  doc-archive/two-layer-track-heads/PLAN_payload_v2.md.
- AAAA, AAAI, IAAA and IIAA never visit code 2 first; code 103 first is reachable only by rare AAAI tracks (one value in
  the v1 fit). The CMSSW default stays v1 (the physicist's word is needed for a switch); a job selects v2 with
  smartPixelsNanoParams(process, v3={"payloadManifest": "L1Trigger/Phase3SmartPixels/data/refit_v3/v2/manifest.json"}).
