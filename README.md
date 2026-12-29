[![DOI](https://img.shields.io/badge/DOI-10.82901%2Fnemar.nm000562-blue)](https://doi.org/10.82901/nemar.nm000562)

# Perception human LOC: utah array recordings

The original source files are not part of this NEMAR copy (removed on 2026-12-25).

## What this dataset is

BIDS (raw) iEEG dataset of intracortical recordings with five 96-channel Utah microelectrode arrays (Blackrock Neurotech) in the
lateral occipital cortex (LO) of four refractory-epilepsy patients at University Hospitals Leuven. The source is the figshare
release "Perception human LOC: utah array recordings" by Michael Vanhoyland, Peter Janssen and Tom Theys
(doi:10.6084/m9.figshare.28319411.v1, CC BY 4.0), the supplement to Vanhoyland et al., "Single-neuron correlates of visual
consciousness in human lateral occipital complex", Nature Communications (doi:10.1038/s41467-025-67077-w).

This deposit is a BIDS conversion of that release. The signal values are the original A/D counts (see Conversion).

Release description (verbatim from the figshare record):

> "This file contains the RAW data from 5 Utah-array recordings in the lateral occipital complex in humans from 5 visual/perception experiments:
> 1. Category. In this experiment, 10 different object categories are presented (Human faces, human bodies, monkey faces, monkey bodies, fruits, animals, tools, objects controlled for monkey bodies, objects controlled for human bodies)
> 2. Non-scrambled vs scrambled: typical LO-localizer with scrambled and non-scrambled images, subdivided in Color or grayscale. Each group contains 21 stimuli for a total of 84 stimuli.
> 3. Backward masking with 2 variations: variation 1 with stimuli from the Category experiment, variation 2 with stimuli from the non-Scrambled vs scrambled stimuli.
> 4. Rivalry: experiment with 5 condition: Binocular presentation of a face (1) or place (2) for 10 seconds. Binocular presentation of face and place alternating at 1 Hz for 10 seconds (3). Binocular rivalry with face in dominant en place in non-dominant eye (4) or the other way around (5).
> 5. Flash suppression: each trial lasts 1400 ms. During the first 1000 ms, a face or place is presented. After 1000 ms, the initial image continues, or perception changes through real alternation of flash suppression for a total of 6 conditions.
> 6. Mondrian: isolated responses to mondrians presented for 250 ms
> 7. Category 16 ms: isolated responses to the same stimuli from the category experiment, but only presented for 16 ms."

Each folder might contain the following dataformats:
- log or .m : the logfile
- ns6: raw recordings sampled at 30 kHz
- ns2: downsampled LFP at 1000 Hz
- nev: MUA timestamps that passed the detection threshold (-3 SD of the noise)
- nex5: offline-spike-sorted SUA from the nev file
- _COMBINED.mat: data already segmented into trials from the log, ns2, nev and, if available, nex5

Synchronisation: photo-events in the .log or .m file correspond to the rising edges on analog input 2 (AIP2), which is channel 130
of the ns2 file. The nev and ns2 files share one timeline.

## Paradigms

### Five core paradigms (converted and included)

| Paradigm | BIDS `task-` label | Release folder | Participants |
|---|---|---|---|
| Category | `category` | `CATEGORY` | sub-01 to sub-04 |
| Non-scrambled vs scrambled | `nscscr` | `NSC_SCR` | sub-01 to sub-04 |
| Backward masking | `backwardmasking`; `backwardmaskingvar1`, `backwardmaskingvar2` | `BACKWARD MASKING` | sub-01, sub-03, sub-04 (`backwardmasking`); sub-02 (`var1` and `var2`) |
| Binocular rivalry | `binocularrivalry` | `BINOCULAR RIVALRY` | sub-01 to sub-04 |
| Flash suppression | `flashsuppression` | `FLASH SUPPRESSION` | sub-02, sub-03, sub-04 |

The backward-masking folder of array A2 holds two variations, so sub-02 has `backwardmaskingvar1` and `backwardmaskingvar2`. The
other participants have a single `backwardmasking` task. `run-<n>` is the `PART<n>` of a release file name, one session split into several files.

### Supplementary tasks (listed in the release description, not included)

The release description also lists two further experiments, **Mondrian** (isolated responses to Mondrians, 250 ms) and
**Category 16 ms** (isolated responses to the category stimuli, 16 ms). The Figshare release has no folder for either, so they are
**absent** from this BIDS dataset. No task label exists for them, and no recording was converted for them.

## Content

- 64 BrainVision recordings (`.vhdr`), 32 `acq-*lfp` files and 32 `acq-*raw` files, one pair per NSx file pair.
- 4 participants (`sub-01` to `sub-04`), 5 arrays (A1 to A5), 0 sessions (each subject has a single sessionless `ieeg/` directory).
- Recording time: 11.51 h of LFP stream (`acq-*lfp`) and 11.47 h of raw stream (`acq-*raw`), from `RecordingDuration` in the sidecars.

Recordings per participant and task (LFP files; each has a matching raw file):

| participant | task | recordings |
|---|---|---|
| sub-01 | backwardmasking | 2 |
| sub-01 | binocularrivalry | 1 |
| sub-01 | category | 1 |
| sub-01 | nscscr | 1 |
| sub-02 | backwardmaskingvar1 | 1 |
| sub-02 | backwardmaskingvar2 | 2 |
| sub-02 | binocularrivalry | 1 |
| sub-02 | category | 1 |
| sub-02 | flashsuppression | 1 |
| sub-02 | nscscr | 1 |
| sub-03 | backwardmasking | 2 |
| sub-03 | binocularrivalry | 2 |
| sub-03 | category | 3 |
| sub-03 | flashsuppression | 2 |
| sub-03 | nscscr | 2 |
| sub-04 | backwardmasking | 3 |
| sub-04 | binocularrivalry | 1 |
| sub-04 | category | 2 |
| sub-04 | flashsuppression | 1 |
| sub-04 | nscscr | 2 |

## Conversion

Converted to BIDS iEEG (`DatasetType`: `raw`) with `code/convert_to_bids.py`. Each Blackrock NSx file becomes one BrainVision recording
(`INT_16`; stored value = count x NSx resolution from the NSx extended header, so every sample is the original A/D count):

- `acq-<array>lfp`: the `.ns2` stream, **sampled at 1000 Hz** (`SamplingFrequency` 1000.0 in all 32 `acq-*lfp` sidecars). Array
  electrodes plus analog inputs.
- `acq-<array>raw`: the `.ns6` stream, **sampled at 30000 Hz** (`SamplingFrequency` 30000.0 in all 32 `acq-*raw` sidecars).

Channel names are the NSx labels prefixed by the array (`A1chan*` on array A1; `A2elec*` to `A5elec*` on arrays A2 to A5). The array electrodes are typed `SEEG` because BIDS
has no type for penetrating microelectrodes. The three analog inputs are typed `ADC` (the photodiode is analog input 2, NSx electrode
id 130). Files with more than one NSx data packet (an acquisition pause) are written back to back with a `New Segment` marker and a
`Comment` marker giving each packet's NSx timestamp. No padding is inserted.

**Channel counts** (`SEEGChannelCount` in each sidecar, and `channels.tsv` rows = SEEG electrodes + 3 ADC):

- **96 SEEG electrodes (99 rows in `channels.tsv`)**: 58 of the 64 recordings, including every recording of arrays A2 to A5, and the four
  `acq-A1lfp` recordings other than sub-01 `category`.
- **86 SEEG electrodes (89 rows)**: all five `acq-A1raw` recordings of sub-01 (`backwardmasking` run-1 and run-2, `binocularrivalry`,
  `category`, `nscscr`).
- **87 SEEG electrodes (90 rows)**: one recording, `sub-01_task-category_acq-A1lfp` (its raw counterpart has 86).

So 86 and 87 occur only on array A1 (sub-01). The raw recordings leave out ten electrodes: A1chan3, 4, 6, 8,
11, 12, 22, 44, 65 and 75. The LFP recordings that still contain them hold only a constant value there: all ten in four recordings, and
A1chan75 in `category`. These 41 rows are marked `bad` in `channels.tsv`. The release does not record a reason.

## Participants

sub-01 = array A1, sub-02 = A2, sub-03 = A3 + A4, sub-04 = A5. `participants.tsv` lists participant age, sex, and recorded array labels.

## Localisation

All arrays are in lateral occipital cortex (release title; paper). No per-electrode coordinates are released, so `electrodes.tsv`
(per-subject `*_space-Other_electrodes.tsv`) has n/a coordinates with the array as `group`. The paper (Fig. 1A) gives the MNI coordinates
of the array centres: A1 (42, -76, -10); A2 (-35, -89, -8); A3 (-41, -83, 9); A4 (-38, -84, -5); A5 (51, -66, 19).

## Source files not included

The figshare record also holds spike files (`.nev`, `.nex5`), trial-aligned MATLAB files (`_COMBINED.mat`) and task log files (`.log`, `.m`).
They are not in this copy. Trial events were not parsed into `events.tsv`: the log format is lab-specific, and the `_COMBINED.mat` files
hold the authors' trial segmentation.

## Privacy

The BrainVision header and marker files (64 each) hold no person names, user paths, e-mail addresses or exact dates. `acq_time` is `n/a`.

## Directory layout

```
dataset_description.json      BIDS metadata (Name, License CC-BY-4.0, DatasetType raw, Version 1.0.10)
README                        this file
CHANGES                       version history
LICENSE                       CC-BY-4.0 licence text
participants.tsv              one row per participant (sub-01 to sub-04)
participants.json             column descriptions
scans.json                    description of acq_time in the sub-XX_scans.tsv files
code/                         conversion scripts and report (see code/README.md)
derivatives/neuralreport/     QC summary (README, summary.json, report.html, dataset_description.json)
sub-01/ ... sub-04/
  sub-XX_scans.tsv            acq_time of each recording (subject root)
  ieeg/
    sub-XX_space-Other_coordsystem.json
    sub-XX_space-Other_electrodes.tsv
    sub-XX_task-<label>_acq-<array>{lfp,raw}[_run-<n>]_ieeg.{vhdr,vmrk,eeg,json}
    sub-XX_task-<label>_acq-<array>{lfp,raw}[_run-<n>]_channels.tsv
```

There is no `ses-` level. `scans.json` and the four `sub-XX_scans.tsv` files exist.

## Provenance

Converted with `code/convert_to_bids.py`. The conversion report records a round-trip check for all 64 recordings (`roundtrip_all_ok`: true): each BIDS `.eeg` payload
against the NSx payload (sha256) and an MNE read-back matching count x resolution.

## Correction (re-conversion of 23 LFP recordings)

The first release of this dataset read 23 of the `.ns2` files 9 bytes off. Those files (re-written by the authors) start each data
segment with an empty NSx data packet, which the original reader took as "length unknown, read to the end of the file". The affected
recordings were re-converted with `code/nsx_fix.py` (empty packets skipped). Their samples are again the original A/D counts, verified
per file (payload sha256, MNE read-back, and a signal sanity check: per-channel std, lag-1 autocorrelation, neighbour correlation,
sample count vs RecordingDuration). Their durations are shorter than in the first release, because the misread included packet
headers and the second segment's header bytes.

## Citation and contact

Michael Vanhoyland, Peter Janssen, Tom Theys. "Perception human LOC: utah array recordings". https://figshare.com/articles/dataset/28319411.
Supplement to Vanhoyland et al., "Single-neuron correlates of visual consciousness in human lateral occipital complex", Nature
Communications, doi:10.1038/s41467-025-67077-w.

## Licence and ethics status

- Licence: CC-BY-4.0 (`License` in `dataset_description.json`, the `LICENSE` file, and the open licence stated by the source record).
- Ethics approvals recorded in `dataset_description.json`: Ethics Committee Research UZ / KU Leuven (Ethische Commissie Onderzoek UZ/KU Leuven), approved study number s53126 (paper methods).

## At a glance

- 4 participants (sub-01 to sub-04), 0 sessions, 5 arrays, 64 BrainVision recordings (32 `acq-*lfp` at 1000 Hz, 32 `acq-*raw` at 30000 Hz).
- Five core paradigms: category, nscscr, backwardmasking (with backwardmaskingvar1 and backwardmaskingvar2 for sub-02), binocularrivalry, flashsuppression.
- Supplementary tasks named in the release description but absent here: Mondrian and Category 16 ms.
- Channel counts: 96 SEEG per recording except array A1 (86 in the raw files, 87 in one LFP file; 41 rows without signal are marked bad), plus 3 ADC analog channels per recording.
