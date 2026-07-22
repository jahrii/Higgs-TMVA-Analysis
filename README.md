# Higgs TMVA Analysis

## Description

Signal and background classification for Higgs analysis using WHIZARD, ROOT, FastJet and TMVA.

## Workflow

WHIZARD generation
↓
LHE files
↓
ROOT conversion
↓
Event reconstruction
↓
TMVA BDT classification
↓
Signal/Background plots


## Variables

- m_rec
- sum_E
- sum_PT
- cos_theta


## Software

- ROOT
- WHIZARD
- FastJet
- TMVA


## Main codes

### convert_root.cpp

Convert WHIZARD LHE events into ROOT TTree.

### TMVA_train.cpp

Train BDT classifier and evaluate ROC.

### plot_combined.cpp

Create normalized signal/background distributions.


## Output

The analysis produces:

- ROOT trees
- TMVA classification
- Signal/background comparison plots
