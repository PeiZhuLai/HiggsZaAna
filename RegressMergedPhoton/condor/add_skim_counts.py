#!/usr/bin/env python3
"""Write the number of processed and of stored events into a skimmed MLNanoAOD file (tree Skim, one entry).
The stored events alone cannot show whether the whole MiniAOD file was processed.
    python3 add_skim_counts.py <file.root> <framework job report>"""
import sys
import xml.etree.ElementTree as ET
from array import array

import ROOT

out, fjr = sys.argv[1:]
n = [int(x.text) for x in ET.parse(fjr).getroot().iter("EventsRead")]
if len(n) != 1:
    raise SystemExit(f"{fjr}: expected one input file, found {len(n)}")
f = ROOT.TFile.Open(out, "UPDATE")
stored = f.Get("Events").GetEntries()
f.cd()
t = ROOT.TTree("Skim", "events processed and stored")
a, b = array("q", n), array("q", [stored])
t.Branch("nProcessed", a, "nProcessed/L")
t.Branch("nStored", b, "nStored/L")
t.Fill()
t.Write()
f.Close()
print(f"skim: processed {n[0]} stored {stored}")
