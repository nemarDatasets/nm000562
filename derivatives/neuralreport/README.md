# NeuralReport derivatives for nm000562

This reviewer-facing derivative records a header-and-annex-size verification of the 64 BrainVision iEEG recordings. It confirms channel and sampling-frequency agreement, exact `.eeg` payload accounting, zero remainder bytes, zero duration differences against the sidecars, and successful conversion round trips.

The report covers four subjects, 32 LFP recordings at 1000 Hz, 32 RAW recordings at 30000 Hz, and 250,352,444,350 annex bytes. Automated screening covered all 151 BrainVision header/marker files, 15 sampled text/log/M files, and all 25 source MATLAB files, with zero findings or remaining identifiers. Native `.nev` and `.nex5` files are documented as unparsed formats.
