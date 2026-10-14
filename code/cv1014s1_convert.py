"""cv1014 slice 1: d1k-loc-utah (figshare 28319411, Vanhoyland/Janssen/Theys, "Perception human LOC: utah array recordings",
CC BY 4.0) -> iEEG-BIDS. Run INSIDE Voyager Jobs.

Modes
  python cv1014s1_convert.py convert <PARADIGM> [nproc]   one paradigm folder (CATEGORY, NSC_SCR, "BACKWARD MASKING",
                                                         "BINOCULAR RIVALRY", "FLASH SUPPRESSION"): NSx -> BrainVision + sourcedata
  python cv1014s1_convert.py finalize                    top-level files, participants, scans, electrodes, README, report

Signals: every Blackrock NSx file (.ns2 1 kS/s LFP, .ns6 30 kS/s broadband) becomes one BrainVision recording, INT_16 with the
per-channel NSx resolution, so every stored value is the original A/D count (the NSx data payload is int16 multiplexed, i.e.
byte-identical to BrainVision MULTIPLEXED INT_16; verified by sha256 of payload vs .eeg and an MNE read-back).
Sourcedata (sourcedata/figshare-28319411/<PARADIGM>/ARRAYn/...): NEV (time origin -> YYYY-01-01, comment packets date-scrubbed),
text logs/.m (dates -> YYYY-01-01), _COMBINED.mat (MAT userblock 'Created on' -> 'Jan 01 YYYY'), nex5 hardlinked when no
date/identifier is found in its header. NSx originals are NOT copied (lossless in the BIDS recordings; their headers carry
the full recording date).
Privacy rule (ADR 0091): recording dates keep the year only (month and day -> 01 January), time of day kept."""
import calendar, glob, hashlib, json, os, re, shutil, struct, sys, datetime
from multiprocessing import Pool
import numpy as np

R = os.environ.get("R", "/voyager/ceph/groups/sdp190/bpinto/ieeg-nemar-20261005")
sys.path.insert(0, os.path.join(R, "harness"))
from o5c_B_common import wtsv, wjson, write_vhdr, write_channels, ieeg_sidecar, dataset_description, bidsignore, wjson_any, sha256_file  # noqa

X = os.path.join(R, "work/open500/d1k-003/_x")
W = os.path.join(R, "work/d1k-loc-utah")
OUT = os.path.join(W, "bids"); REP = os.path.join(W, "reports"); RREC = os.path.join(REP, "rec")
FIG = "28319411"; DOI = "10.6084/m9.figshare.28319411.v1"; URL = f"https://figshare.com/articles/dataset/{FIG}"
PAPER_DOI = "10.1038/s41467-025-67077-w"
SD = os.path.join(OUT, "sourcedata", f"figshare-{FIG}")
CONV = "harness/cv1014s1_convert.py (ieeg-nemar-20261005 campaign, conversion wave cv1014, slice 1)"
CONV_OLD = "conversion wave 2026-10-14, slice 1"

PARADIGMS = {"CATEGORY": "category", "NSC_SCR": "nscscr", "BACKWARD MASKING": "backwardmasking", "BINOCULAR RIVALRY": "binocularrivalry",
             "FLASH SUPPRESSION": "flashsuppression"}
# array -> participant (paper: 4 patients, 5 arrays; patient 3 had two arrays; mapping A3+A4 -> patient 3 confirmed from the
# NSx time origins (simultaneous recordings) and the paper's MNI coordinates (A3, A4 both left; patient 3 = two LOC arrays))
ARR2SUB = {"A1": "01", "A2": "02", "A3": "03", "A4": "03", "A5": "04"}
TASKS = {
    "category": "Category experiment: 10 object categories presented (human faces, human bodies, monkey faces, monkey bodies, fruits, animals, tools, objects controlled for monkey bodies, objects controlled for human bodies) (release description)",
    "nscscr": "Non-scrambled vs scrambled: LO localizer with scrambled and non-scrambled images, colour or grayscale, 21 stimuli per group, 84 stimuli (release description)",
    "backwardmasking": "Backward masking: target (16 ms) followed by a masking Mondrian (250 ms) after a variable delay; patients verbally report the percept (release description; paper Fig. 2B). Variation not stated in the file name",
    "backwardmaskingvar1": "Backward masking, variation 1: targets from the Category experiment (release description)",
    "backwardmaskingvar2": "Backward masking, variation 2: targets from the non-scrambled vs scrambled stimuli (release description)",
    "binocularrivalry": "Binocular rivalry, 5 conditions: binocular face (1) or place (2) for 10 s, binocular face/place alternating at 1 Hz for 10 s (3), rivalry with face in the dominant and place in the non-dominant eye (4) or the reverse (5) (release description; 24 s trials for patient 1 per the paper)",
    "flashsuppression": "Flash suppression: 1400 ms trials; face or place for 1000 ms, then the image continues or perception changes through real alternation or flash suppression, 6 conditions (release description)",
}


def nfix(s):
    return re.sub(r"\.+$", "", s)


def parse_name(paradigm, path):
    """Return (array, task, run) from the release path."""
    b = nfix(os.path.basename(path).rsplit(".", 1)[0])
    arr = re.match(r"A(\d)_", b).group(0)[:2]
    task = PARADIGMS[paradigm]
    m = re.search(r"VAR(\d)", b)
    if m:
        task += f"var{m.group(1)}"
    m = re.search(r"_PART(\d)$", b, re.I)
    run = int(m.group(1)) if m else None
    return arr, task, run


# ---------------------------------------------------------------- NSx
def read_nsx(p):
    with open(p, "rb") as f:
        h = f.read(314)
        assert h[:8] == b"NEURALCD", h[:8]
        hdr_bytes = struct.unpack("<I", h[10:14])[0]
        period, tres = struct.unpack("<II", h[286:294])
        origin = struct.unpack("<8H", h[294:310]); nch = struct.unpack("<I", h[310:314])[0]
        chans = []
        for i in range(nch):
            e = f.read(66)
            assert e[:2] == b"CC"
            dmin, dmax, amin, amax = struct.unpack("<hhhh", e[22:30])
            hpf, hpo, hpt, lpf, lpo, lpt = struct.unpack("<IIHIIH", e[46:66])
            chans.append({"id": struct.unpack("<H", e[2:4])[0], "label": e[4:20].split(b"\x00")[0].decode("latin-1"), "connector": e[20], "pin": e[21],
                          "dmin": dmin, "dmax": dmax, "amin": amin, "amax": amax, "units": e[30:46].split(b"\x00")[0].decode("latin-1"),
                          "hp_hz": hpf / 1000.0, "lp_hz": lpf / 1000.0})
        assert f.tell() == hdr_bytes
        size = os.path.getsize(p); packets = []; pos = hdr_bytes; warn = []
        while pos < size:
            f.seek(pos); ph = f.read(9)
            if len(ph) < 9:
                warn.append(f"{len(ph)} trailing bytes ignored"); break
            if ph[0] != 1:
                warn.append(f"unexpected packet flag {ph[0]} at {pos}; stopping ({size - pos} bytes ignored)"); break
            ts, npts = struct.unpack("<II", ph[1:9])
            avail = (size - pos - 9) // (2 * nch); inferred = False
            if npts == 0 or npts > avail:
                npts, inferred = avail, True
            if npts == 0:
                warn.append(f"empty packet at {pos}"); pos += 9; continue
            packets.append({"offset": pos + 9, "timestamp": ts, "n": npts, "n_inferred": inferred}); pos += 9 + npts * 2 * nch
    return {"ver": f"{h[8]}.{h[9]}", "label": h[14:30].split(b"\x00")[0].decode("latin-1"), "comment": h[30:286].split(b"\x00")[0].decode("latin-1", "replace").strip(), "period": period, "tres": tres, "sfreq": tres / period,
            "origin": origin, "nch": nch, "chans": chans, "packets": packets, "warnings": warn}


def read_nsx_origin(p):
    with open(p, "rb") as f:
        h = f.read(314)
    return struct.unpack("<8H", h[294:310])


def ch_type(lab):
    return "ADC" if re.sub(r"^A\d", "", lab).lower().startswith(("ainp", "aip", "analog")) else "SEEG"


def convert_nsx(args):
    paradigm, p = args
    arr, task, run = parse_name(paradigm, p)
    sub = ARR2SUB[arr]
    kind = "lfp" if p.lower().endswith(".ns2") else "raw"
    meta = read_nsx(p)
    sf = meta["sfreq"]; nch = meta["nch"]
    names = [arr + c["label"] for c in meta["chans"]]
    res = [(c["amax"] - c["amin"]) / (c["dmax"] - c["dmin"]) for c in meta["chans"]]
    units = ["uV" if c["units"] in ("uV", "µV") else c["units"] for c in meta["chans"]]
    types = [ch_type(c["label"]) for c in meta["chans"]]
    D = os.path.join(OUT, f"sub-{sub}", "ieeg"); os.makedirs(D, exist_ok=True)
    stem = f"sub-{sub}_task-{task}_acq-{arr}{kind}" + (f"_run-{run}" if run else "")
    base = os.path.join(D, stem + "_ieeg")
    markers = []; pos = 0; hs = hashlib.sha256()
    with open(p, "rb") as fi, open(base + ".eeg", "wb") as fo:
        for k, pk in enumerate(meta["packets"]):
            if k > 0:
                markers.append(("New Segment", "", pos, 1))
            markers.append(("Comment", f"NSx data packet {k + 1}: timestamp {pk['timestamp']} ({pk['timestamp'] / meta['tres']:.6f} s since the NSx time origin), {pk['n']} samples" + (" (length inferred from file size)" if pk["n_inferred"] else ""), pos, 1))
            fi.seek(pk["offset"]); left = pk["n"] * 2 * nch
            while left:
                b = fi.read(min(left, 1 << 26))
                assert b, "short read"
                fo.write(b); hs.update(b); left -= len(b)
            pos += pk["n"]
    n_total = pos
    write_vhdr(base, nch, sf, names, units, fmt="INT_16", resolutions=res,
               comment=f"{CONV}; lossless INT_16 copy of {os.path.basename(p)} (NSx {meta['ver']}); value = count x resolution", markers=markers)
    extra = [{"low_cutoff": c["hp_hz"] if c["hp_hz"] else "n/a", "high_cutoff": c["lp_hz"] if c["lp_hz"] else "n/a", "group": arr if t == "SEEG" else "n/a",
              "reference": "subdural reference wire" if t == "SEEG" else "n/a",
              "description": (f"Utah-array microelectrode, NSx label {c['label']} of array {arr} (electrode id {c['id']}, connector {c['connector']} pin {c['pin']}); BIDS has no type for penetrating microelectrodes, SEEG is used" if t == "SEEG"
                              else f"Blackrock analog input, NSx label {c['label']} of array {arr} (electrode id {c['id']})" + (" (photodiode: rising edges = photo-events of the log, release description)" if c["id"] == 130 else ""))}
             for c, t in zip(meta["chans"], types)]
    write_channels(os.path.join(D, stem + "_channels.tsv"), names, types, units, sf, extra=extra)
    o = meta["origin"]; origin_basis = "own NSx header"
    if kind == "lfp":
        # most .ns2 files were re-written by the authors in 2023-2024 (their time origin is the re-write time): use the paired .ns6
        sib = [f for f in glob.glob(os.path.join(os.path.dirname(p), "*.ns6")) if nfix(os.path.basename(f)[:-4]) == nfix(os.path.basename(p)[:-4])]
        if sib:
            o6 = read_nsx_origin(sib[0])
            if tuple(o6[:4]) != tuple(o[:4]) or abs((o6[4] * 3600 + o6[5] * 60 + o6[6]) - (o[4] * 3600 + o[5] * 60 + o[6])) > 5:
                origin_basis = f"paired {os.path.basename(sib[0])} (the .ns2 header origin differs: file re-written later)"
            else:
                origin_basis = "own NSx header (equal to the paired .ns6)"
            o = o6
    acq_time = f"{o[0]:04d}-01-01T{o[4]:02d}:{o[5]:02d}:{o[6]:02d}"
    sc = ieeg_sidecar(task, sf, n_total / sf, types, 50, "Subdural reference wire; ground wires placed epidurally (paper methods)", manufacturer="Blackrock Neurotech",
                      ManufacturersModelName=f"NeuroPort NSP with Cereplex M head stage (paper); NSx file label '{meta['label']}'",
                      TaskDescription=TASKS[task], InstitutionName="University Hospitals Leuven (UZ Leuven)", ElectrodeManufacturer="Blackrock Neurotech",
                      ElectrodeManufacturersModelName="Utah Array, 96 channels (paper)",
                      HardwareFilters={"NSx extended header": {"highpass_Hz": sorted({c["hp_hz"] for c in meta["chans"]}), "lowpass_Hz": sorted({c["lp_hz"] for c in meta["chans"]})}},
                      ElectricalStimulation=False, RecordingType="continuous" if len(meta["packets"]) == 1 else "discontinuous",
                      iEEGPlacementScheme=f"Utah array {arr} in lateral occipital cortex (release title; paper)", iEEGGround="epidural ground wires (paper)")
    sc["PowerLineFrequency"] = 50
    if meta["comment"]:
        sc["NSxFileComment"] = meta["comment"]
    wjson(base + ".json", sc)
    # verification: payload sha256 == .eeg sha256 ; MNE read-back of the first samples vs counts x resolution
    eeg_sha = sha256_file(base + ".eeg")
    import mne
    rr = mne.io.read_raw_brainvision(base + ".vhdr", preload=False, verbose="error")
    chk = {"payload_sha256_equal": eeg_sha == hs.hexdigest(), "n_times_ok": rr.n_times == n_total, "n_ch_ok": len(rr.ch_names) == nch}
    k = min(30000, meta["packets"][0]["n"])
    X0 = np.memmap(p, dtype="<i2", mode="r", offset=meta["packets"][0]["offset"], shape=(k, nch))
    A = rr.get_data(start=0, stop=k)
    err = 0.0
    for ci in sorted({0, 1, nch // 2, nch - 1}):
        f = 1e-6 if units[ci] == "uV" else (1e-3 if units[ci] == "mV" else 1.0)
        err = max(err, float(np.max(np.abs(A[ci] / f - np.asarray(X0[:, ci], dtype=np.float64) * res[ci]))))
    chk["max_abs_err_phys"] = err
    chk["ok"] = chk["payload_sha256_equal"] and chk["n_times_ok"] and chk["n_ch_ok"] and err < 1e-6
    r = {"src": os.path.relpath(p, X), "stem": stem, "sub": sub, "array": arr, "task": task, "kind": kind, "run": run, "sfreq": sf, "n_channels": nch,
         "n_seeg": types.count("SEEG"), "n_adc": types.count("ADC"), "n_samples": n_total, "duration_s": n_total / sf, "packets": meta["packets"],
         "origin_private": list(o), "origin_own_private": list(meta["origin"]), "origin_basis": origin_basis, "acq_time": acq_time, "label": meta["label"], "nsx_version": meta["ver"], "units": sorted(set(units)),
         "warnings": meta["warnings"], "roundtrip": chk, "eeg_sha256": eeg_sha, "bytes": os.path.getsize(base + ".eeg")}
    wjson_any(os.path.join(RREC, stem + ".json"), r)
    print(stem, f"{n_total / sf / 60:.1f} min", len(meta["packets"]), "pk", "RT_OK" if chk["ok"] else "RT_FAIL", flush=True)
    return r


# ---------------------------------------------------------------- sourcedata
# fixed-length rewrites (byte length preserved so binary containers stay valid)
TXT_PATS = [
    (re.compile(rb"\b((?:19|20)\d\d)([-/.])(\d{1,2})\2(\d{1,2})\b"), lambda m: m.group(1) + m.group(2) + b"01".rjust(len(m.group(3)), b"0")[-len(m.group(3)):] + m.group(2) + b"01".rjust(len(m.group(4)), b"0")[-len(m.group(4)):]),
    (re.compile(rb"\b(\d{1,2})([-/.])(\d{1,2})\2((?:19|20)\d\d)\b"), lambda m: b"01".rjust(len(m.group(1)), b"0")[-len(m.group(1)):] + m.group(2) + b"01".rjust(len(m.group(3)), b"0")[-len(m.group(3)):] + m.group(2) + m.group(4)),
    (re.compile(rb"\b(\d{1,2})([ -])(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)([ -])((?:19|20)\d\d)\b", re.I), lambda m: b"01".rjust(len(m.group(1)), b"0")[-len(m.group(1)):] + m.group(2) + b"Jan" + m.group(4) + m.group(5)),
    (re.compile(rb"\b(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)( +)(\d{1,2})( [\d:]{8} | |, )((?:19|20)\d\d)\b", re.I), lambda m: b"Jan" + m.group(2) + b"01".rjust(len(m.group(3)), b"0")[-len(m.group(3)):] + m.group(4) + m.group(5)),
    (re.compile(rb"\b((?:19|20)\d\d)(\d\d)(\d\d)(_\d{4,6})\b"), lambda m: m.group(1) + b"0101" + m.group(4)),
    (re.compile(rb"\b(Mon|Tue|Wed|Thu|Fri|Sat|Sun)(day|sday|nesday|rsday|urday)?\b(?=,? +(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec|\d))", re.I), lambda m: b"Xxx" + (b"x" * len(m.group(2)) if m.group(2) else b"")),
]


def scrub_bytes(b):
    n = 0
    for pat, fn in TXT_PATS:
        new = []; last = 0
        for m in pat.finditer(b):
            rep = fn(m); assert len(rep) == m.end() - m.start(), (m.group(0), rep)
            new.append(b[last:m.start()]); new.append(rep); last = m.end(); n += 1
        if new:
            new.append(b[last:]); b = b"".join(new)
    return b, n


YMD8 = re.compile(rb"(?<!\d)((?:19|20)\d\d)(0[1-9]|1[0-2])(0[1-9]|[12]\d|3[01])(?!\d)")


def copy_text(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    b, n = scrub_bytes(open(src, "rb").read())
    if src.lower().endswith(".log"):  # nx3k data paths / PathData 'Date': 'YYYYMMDD'
        b, k = YMD8.subn(lambda m: m.group(1) + b"0101", b); n += k
    open(dst, "wb").write(b); os.chmod(dst, 0o644)
    return {"dst": os.path.relpath(dst, OUT), "bytes": len(b), "dates_set_to_year_0101": n, "sha256_src": sha256_file(src)}


def jan1_dow(y):
    return (datetime.date(y, 1, 1).weekday() + 1) % 7  # SYSTEMTIME: Sunday = 0


def copy_nev(src, dst):
    """Copy NEV; time origin month/day -> 01/01 (weekday recomputed), comment packets (id 0xFFFF) date-scrubbed in place (fixed length)."""
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(src, "rb") as fi:
        h = bytearray(fi.read(336))
        assert h[:8] == b"NEURALEV"
        hb, pb = struct.unpack("<II", h[12:20])
        st = list(struct.unpack("<8H", h[28:44])); old = list(st)
        st[1] = 1; st[3] = 1; st[2] = jan1_dow(st[0])
        h[28:44] = struct.pack("<8H", *st)
        ext = bytearray(fi.read(hb - 336))
        eb, ne = scrub_bytes(bytes(ext))
        n_comment = 0; n_scrub = ne; texts = set()
        with open(dst, "wb") as fo:
            fo.write(bytes(h)); fo.write(eb)
            CH = (1 << 26) // pb * pb
            while True:
                b = fi.read(CH)
                if not b:
                    break
                npk = len(b) // pb
                A = np.frombuffer(b[:npk * pb], dtype=np.uint8).reshape(npk, pb)
                ids = A[:, 4].astype(np.uint16) | (A[:, 5].astype(np.uint16) << 8)
                ci = np.nonzero(ids == 0xFFFF)[0]
                if len(ci):
                    bb = bytearray(b)
                    for i in ci:
                        seg = bytes(bb[i * pb:(i + 1) * pb]); n_comment += 1
                        s2, k = scrub_bytes(seg)
                        if k:
                            bb[i * pb:(i + 1) * pb] = s2; n_scrub += k
                        if len(texts) < 200:
                            texts.add(seg[12:].split(b"\x00")[0].decode("latin-1", "replace")[:120])
                    b = bytes(bb)
                fo.write(b)
    os.chmod(dst, 0o644)
    return {"dst": os.path.relpath(dst, OUT), "bytes": os.path.getsize(dst), "time_origin_new": st, "time_origin_old_private": old, "comment_packets": n_comment,
            "date_strings_scrubbed": n_scrub, "comment_texts_private": sorted(texts)[:200], "sha256_src": sha256_file(src)}


def copy_mat(src, dst, nhead=116):
    """MAT v5/v7.3: header text 'Created on: Www Mmm dd hh:mm:ss yyyy' -> fixed-length scrub of the first nhead bytes; rest byte-identical."""
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(src, "rb") as fi, open(dst, "wb") as fo:
        head = fi.read(nhead)
        nh, n = scrub_bytes(head)
        fo.write(nh); shutil.copyfileobj(fi, fo, 1 << 26)
    os.chmod(dst, 0o644)
    r = {"dst": os.path.relpath(dst, OUT), "bytes": os.path.getsize(dst), "header_old_private": head.decode("latin-1", "replace").strip(), "header_new": nh.decode("latin-1", "replace").strip(),
         "dates_scrubbed": n, "sha256_src": sha256_file(src)}
    if nhead == 116 and b"MATLAB 7.3" in head:
        r["hdf5_fix"] = h5_fix(dst)
    return r


def h5_fix(p):
    """In place on the COPY: every MATLAB char dataset is date-scrubbed (fixed length); numeric 'DateTimeRaw' (NPMK
    [year month weekday day h m s ms]) -> month/day 01/01. Returns counts + changed values (private)."""
    import h5py
    ch = {"n_items": 0, "n_char": 0, "char_changed": [], "datetimeraw_changed": []}
    with h5py.File(p, "r+") as h:
        def vis(name, o):
            ch["n_items"] += 1
            if not isinstance(o, h5py.Dataset):
                return
            mc = o.attrs.get("MATLAB_class", b""); mc = mc.decode() if isinstance(mc, bytes) else str(mc)
            last = name.rsplit("/", 1)[-1]
            if mc == "char" and 0 < o.size < 100000:
                ch["n_char"] += 1
                a = np.asarray(o[()])
                flat = a.flatten(order="F")
                if flat.max(initial=0) > 255:
                    return
                s = bytes(int(c) for c in flat)
                s2, k = scrub_bytes(s)
                if (last in ("FilePath", "Filepath", "filepath", "PathName") or (last == "Filename" and "MetaTags" in name)) and s.strip():
                    # NPMK MetaTags.FilePath / Filename: lab acquisition folder / file name (patient folder, month, implantation day) -> redacted, same length
                    s2 = b"[redacted]"[:len(s)].ljust(len(s), b" "); k = max(k, 1)
                if k:
                    new = np.frombuffer(s2, dtype=np.uint8).astype(a.dtype).reshape(a.shape, order="F")
                    o[...] = new
                    ch["char_changed"].append([name, s.decode("latin-1")[:120], s2.decode("latin-1")[:120]])
            elif last == "DateTimeRaw" and o.dtype.kind in "fiu" and o.size >= 4:
                a = np.asarray(o[()]); f = a.flatten(order="F").copy(); old = f.tolist()
                f[1] = 1; f[3] = 1; f[2] = jan1_dow(int(f[0]))
                o[...] = f.reshape(a.shape, order="F")
                ch["datetimeraw_changed"].append([name, old, f.tolist()])
        h.visititems(vis)
    return ch


def link_or_copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if os.path.exists(dst):
        os.remove(dst)
    try:
        os.link(src, dst); how = "hardlink"
    except OSError:
        shutil.copyfile(src, dst); how = "copy"
    return {"dst": os.path.relpath(dst, OUT), "bytes": os.path.getsize(dst), "how": how, "sha256": sha256_file(dst)}


def nex5_check(p):
    """date-like strings in the first 64 KiB (header, variable headers) and the last 1 MiB (NEX5 JSON metadata block)."""
    sz = os.path.getsize(p)
    with open(p, "rb") as f:
        b = f.read(1 << 16); f.seek(max(0, sz - (1 << 20))); t = f.read()
    return scrub_bytes(b)[1] + scrub_bytes(t)[1]


def sourcedata_one(args):
    paradigm, p = args
    rel = os.path.relpath(p, os.path.join(X, paradigm + ".zip.d"))  # "<PARADIGM>/ARRAYn/..."
    dst = os.path.join(SD, rel)
    ext = p.rsplit(".", 1)[-1].lower()
    if ext == "nev":
        r = copy_nev(p, dst)
    elif ext in ("log", "m", "txt"):
        r = copy_text(p, dst)
    elif ext == "mat":
        r = copy_mat(p, dst)
    elif ext == "nex5":
        n = nex5_check(p)
        if n == 0:
            r = link_or_copy(p, dst)
        else:
            r = {"error": "nex5 has date-like strings in header/metadata; not copied", "dst": None}
        r["date_like_in_first_64k"] = n
    else:
        r = {"skipped": os.path.relpath(p, X)}
    r["src"] = os.path.relpath(p, X)
    wjson_any(os.path.join(REP, "sd", re.sub(r"[^A-Za-z0-9_.-]", "_", rel) + ".json"), r)
    print("SD", rel, flush=True)
    return r


def mode_convert(paradigm, nproc, what="all"):
    base = os.path.join(X, paradigm + ".zip.d", paradigm)
    files = sorted(glob.glob(os.path.join(base, "**", "*"), recursive=True))
    nsx = [(paradigm, f) for f in files if f.lower().endswith((".ns2", ".ns6"))] if what in ("all", "nsx") else []
    sd = [(paradigm, f) for f in files if os.path.isfile(f) and not f.lower().endswith((".ns2", ".ns6"))] if what in ("all", "sd") else []
    nsx.sort(key=lambda a: -os.path.getsize(a[1]))
    os.makedirs(RREC, exist_ok=True); os.makedirs(SD, exist_ok=True)
    with Pool(nproc) as pool:
        a = pool.map_async(convert_nsx, nsx, chunksize=1)
        b = pool.map_async(sourcedata_one, sd, chunksize=1)
        rr = a.get(); ss = b.get()
    ok = all(r["roundtrip"]["ok"] for r in rr)
    print(json.dumps({"paradigm": paradigm, "what": what, "n_nsx": len(rr), "n_sd": len(ss), "rt_ok": ok}))
    if ok:
        open(os.path.join(REP, f"CONV_{what}_{paradigm.replace(' ', '_')}.ok"), "w").write(f"{len(rr)} nsx {len(ss)} sd\n")
    print("CONVERT_PARADIGM_OK" if ok else "CONVERT_PARADIGM_RT_FAIL")
    return 0 if ok else 1


# ---------------------------------------------------------------- finalize
PART = {"01": ("24", "M", "A1", "patient 1 of the paper"), "02": ("55", "F", "A2", "patient 2 of the paper"),
        "03": ("58", "F", "A3 and A4", "patient 3 of the paper (two arrays in lateral occipital cortex)"), "04": ("29", "M", "A5", "patient 4 of the paper")}
MNI = {"A1": (42, -76, -10), "A2": (-35, -89, -8), "A3": (-41, -83, 9), "A4": (-38, -84, -5), "A5": (51, -66, 19)}


def mode_finalize():
    import csv, urllib.request
    recs = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(RREC, "*.json")))]
    sds = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(REP, "sd", "*.json")))]
    try:
        rec = json.load(urllib.request.urlopen(f"https://api.figshare.com/v2/articles/{FIG}", timeout=60))
    except Exception as e:
        rec = {"error": repr(e)}
    wjson(os.path.join(SD, f"figshare_article_{FIG}.json"), rec)
    authors = [a["full_name"] for a in rec.get("authors", [])] or ["Michael Vanhoyland", "Peter Janssen", "Tom Theys"]
    lic = (rec.get("license") or {}).get("name", "CC BY 4.0")
    assert lic.replace(" ", "-").upper().startswith("CC-BY-4"), lic
    # simultaneity evidence for sub-03 (A3 and A4)
    by = {}
    for r in recs:
        by.setdefault((r["task"], r["kind"], r["run"]), {})[r["array"]] = r
    simul = []
    for key, d in sorted(by.items(), key=lambda kv: str(kv[0])):
        if "A3" in d and "A4" in d:
            o3, o4 = d["A3"]["origin_private"], d["A4"]["origin_private"]
            t3 = datetime.datetime(o3[0], o3[1], o3[3], o3[4], o3[5], o3[6]); t4 = datetime.datetime(o4[0], o4[1], o4[3], o4[4], o4[5], o4[6])
            simul.append({"task": key[0], "kind": key[1], "run": key[2], "A3_minus_A4_s": (t3 - t4).total_seconds(), "dur_A3_s": d["A3"]["duration_s"], "dur_A4_s": d["A4"]["duration_s"]})
    # order of arrays in time (private evidence only)
    first = {}
    for r in recs:
        o = r["origin_private"]; t = datetime.datetime(o[0], o[1], o[3], o[4], o[5], o[6])
        first[r["array"]] = min(first.get(r["array"], t), t)
    # scans
    scans = {}
    for r in recs:
        scans.setdefault(r["sub"], []).append([f"ieeg/{r['stem']}_ieeg.vhdr", r["acq_time"]])
    for sub, rows in scans.items():
        wtsv(os.path.join(OUT, f"sub-{sub}", f"sub-{sub}_scans.tsv"), ["filename", "acq_time"], sorted(rows))
    wjson(os.path.join(OUT, "scans.json"), {"acq_time": {"Description": "NSx time origin (Blackrock, UTC) of the 30 kS/s .ns6 file (also used for the paired .ns2 LFP file, most of which were re-written by the authors later and carry the re-write time), with month and day set to 01 January (privacy rule of this redistribution, ADR 0091); year and time of day kept"}})
    # vhdr comment written by the convert jobs carried the conversion date: replace by the wave id (same file otherwise)
    for v in glob.glob(os.path.join(OUT, "sub-*", "ieeg", "*.vhdr")):
        t = open(v, encoding="utf-8").read()
        if CONV_OLD in t:
            open(v, "w", encoding="utf-8").write(t.replace(CONV_OLD, "conversion wave cv1014, slice 1"))
    # electrodes (no per-electrode coordinates released)
    for sub in sorted(scans):
        D = os.path.join(OUT, f"sub-{sub}", "ieeg"); names = []
        for ch in sorted(glob.glob(os.path.join(D, "*_channels.tsv"))):
            for row in csv.DictReader(open(ch), delimiter="\t"):
                if row["type"] == "SEEG" and (row["name"], row["group"]) not in names:
                    names.append((row["name"], row["group"]))
        wtsv(os.path.join(D, f"sub-{sub}_space-Other_electrodes.tsv"), ["name", "x", "y", "z", "size", "group"], [[n, "n/a", "n/a", "n/a", "n/a", g] for n, g in names])
        arrs = sorted({g for _, g in names})
        wjson(os.path.join(D, f"sub-{sub}_space-Other_coordsystem.json"), {"iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
              "iEEGCoordinateSystemDescription": "No per-electrode coordinates are released; x, y, z = n/a. group = Utah array label from the release folder names. The paper (Fig. 1A) gives the MNI coordinates of the array centres: " + "; ".join(f"{a} ({', '.join(str(v) for v in MNI[a])})" for a in arrs) + "."})
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "age", "sex", "arrays", "paper_patient"], [[f"sub-{s}", PART[s][0], PART[s][1], PART[s][2], PART[s][3]] for s in sorted(scans)])
    wjson(os.path.join(OUT, "participants.json"), {
        "age": {"Description": "age in years at implantation, from the paper's clinical information (doi:" + PAPER_DOI + ")", "Units": "year"},
        "sex": {"Description": "sex from the paper's clinical information", "Levels": {"M": "male", "F": "female"}},
        "arrays": {"Description": "Utah array label(s) of the release folders (ARRAY1..ARRAY5) recorded in this participant"},
        "paper_patient": {"Description": "patient number in the paper. Array-to-patient assignment: patient 3 is the only patient with two arrays (paper); A3 and A4 recordings start within seconds of each other with equal durations (NSx time origins), and the array hemispheres from the paper's MNI coordinates match the clinical descriptions (A2 left with patient 2's left lesion, A5 right with patient 4's right resection). A1/A2/A5 -> patients 1/2/4 follows the chronological order of the NSx time origins."}})
    nrec = len(recs); hours = sum(r["duration_s"] for r in recs if r["kind"] == "lfp") / 3600
    wjson(os.path.join(OUT, "dataset_description.json"), dataset_description(
        "Vanhoyland-LOC-perception: Utah-array recordings in human lateral occipital complex during five visual perception paradigms",
        authors, "CC-BY-4.0", DOI, URL, [f"https://doi.org/{DOI}", f"https://doi.org/{PAPER_DOI}"],
        f"Cite the figshare dataset doi:{DOI} ({', '.join(authors)}) and Vanhoyland et al., 'Single-neuron correlates of visual consciousness in human lateral occipital complex', Nature Communications (doi:{PAPER_DOI}).",
        ["Ethische Commissie Onderzoek UZ/KU Leuven, study number s53126 (paper methods)"],
        [{"Name": "cv1014s1_convert.py", "Description": "Lossless repackaging of the Blackrock NSx files into BrainVision INT_16 (count x NSx resolution); NEV/log/m/mat/nex5 originals in sourcedata/ with recording dates reduced to the year. Code in code/."}],
        keywords=["lateral occipital complex", "Utah array", "intracortical", "multi-unit activity", "local field potential", "visual consciousness", "backward masking", "binocular rivalry", "flash suppression", "category selectivity"],
        source_version=f"figshare version {rec.get('version', 'n/a')} ({rec.get('published_date', 'n/a')})"))
    desc = re.sub("<[^>]+>", " ", rec.get("description", "")).strip()
    from collections import Counter
    cnt = Counter((r["sub"], r["task"]) for r in recs if r["kind"] == "lfp")
    tbl = "\n".join(f"| sub-{s} | {t} | {n} |" for (s, t), n in sorted(cnt.items()))
    open(os.path.join(OUT, "README"), "w").write(f"""# Utah-array recordings in human lateral occipital complex during five visual perception paradigms

Intracortical recordings with five 96-channel Utah microelectrode arrays (Blackrock Neurotech) implanted in the lateral occipital
cortex (LO) of four refractory-epilepsy patients at University Hospitals Leuven, released on figshare by {', '.join(authors)} as
"{rec.get('title', 'Perception human LOC: utah array recordings')}" (doi:{DOI}, {lic}), supplement to Vanhoyland et al.,
"Single-neuron correlates of visual consciousness in human lateral occipital complex", Nature Communications (doi:{PAPER_DOI}).

Release description: "{desc}"

## Content
{nrec} recordings ({nrec // 2} NSx file pairs), {hours:.2f} h of LFP-stream recording time, 4 participants, 5 arrays.
Each Blackrock NSx file is repackaged as one BrainVision recording (`INT_16`, value = count x resolution from the NSx
extended header, so every sample is the original A/D count):
- `acq-<array>lfp`: the `.ns2` stream (1 kS/s, "downsampled LFP"), array electrodes plus analog inputs;
- `acq-<array>raw`: the `.ns6` stream (30 kS/s, broadband "raw recordings").
Channel names are the NSx labels prefixed by the array (`A1...` to `A5...`). The 96 array electrodes are typed SEEG
because BIDS has no type for penetrating microelectrodes; analog inputs are ADC (the photodiode is analog input 2,
NSx electrode id 130: its rising edges are the photo-events of the `.log`/`.m` files). Files with more than one NSx
data packet (acquisition pause) are written back to back with a `New Segment` marker and a `Comment` marker giving each
packet's NSx timestamp; no padding is inserted.

Tasks (`task-` label = release folder): `category`, `nscscr` (non-scrambled vs scrambled), `backwardmasking`
(`backwardmaskingvar1`/`var2` for array A2, whose folder has two variations), `binocularrivalry`, `flashsuppression`.
`run-<n>` = `PART<n>` of the release file names (one session split into several files).
The release description also lists "Mondrian" and "Category 16 ms" experiments; they have no separate folder in the release.

| participant | task | LFP files |
|---|---|---|
{tbl}

## Participants
sub-01 = array A1, sub-02 = A2, sub-03 = A3 + A4 (recorded simultaneously), sub-04 = A5. Age and sex are from the
paper's clinical information (patients 1-4); see `participants.json` for how arrays were assigned to patients.

## Localisation
All arrays are in lateral occipital cortex (release title; paper). No per-electrode coordinates are released, so
`electrodes.tsv` has n/a coordinates with the array as `group`. The paper (Fig. 1A) gives the MNI coordinates of the array
centres: {'; '.join(f"{a} ({', '.join(str(v) for v in MNI[a])})" for a in MNI)}.

## sourcedata/figshare-{FIG}/
The release folders (`<PARADIGM>/ARRAYn/...`) without the NSx files (which are in the BIDS recordings losslessly): `.nev`
threshold-crossing spike events (-3 SD, with waveforms), `.nex5` offline-sorted single units (Plexon), `_COMBINED.mat`
trial-aligned data built by the authors from the log, ns2, nev and nex5 files, and `.log`/`.m` task log files. They are
byte-identical to the release except that recording dates keep only the year (month and day set to 01 January: NEV
time-origin field, NEV comment packets, date strings in logs, MAT-file header text), following this redistribution's
privacy rule. `code/conversion_report.json` lists every file with its source checksum and the number of changed date
strings. Trial events were not parsed into events.tsv (the log format is lab-specific; the `_COMBINED.mat` files hold the
authors' trial segmentation).

## Provenance
Converted by the ieeg-nemar-20261005 campaign (conversion wave cv1014) with `code/cv1014s1_convert.py`; every BIDS
`.eeg` equals the NSx data payload byte for byte (sha256) and an MNE read-back matches count x resolution.
""")
    cd = os.path.join(OUT, "code"); os.makedirs(cd, exist_ok=True)
    for f in ("cv1014s1_convert.py", "o5c_B_common.py", "b3w3_common.py"):
        shutil.copyfile(os.path.join(R, "harness", f), os.path.join(cd, f))
    bidsignore(OUT, ["sourcedata/", "code/"])
    def pub_sd(s):
        o = {k: v for k, v in s.items() if not k.endswith("_private")}
        if "hdf5_fix" in o:
            h = o["hdf5_fix"]
            o["hdf5_fix"] = {"n_items": h["n_items"], "n_char": h["n_char"], "char_datasets_date_scrubbed": [c[0] for c in h["char_changed"]],
                             "datetimeraw_set_to_jan01": [c[0] for c in h["datetimeraw_changed"]]}
        return o
    pub = {"converter": CONV, "licence": lic, "n_recordings": nrec, "hours_lfp": hours,
           "recordings": [{k: v for k, v in r.items() if not k.endswith("_private")} for r in recs],
           "sourcedata": [pub_sd(s) for s in sds],
           "roundtrip_all_ok": all(r["roundtrip"]["ok"] for r in recs)}
    wjson_any(os.path.join(cd, "conversion_report.json"), pub)
    priv = {"simultaneity_A3_A4": simul, "first_origin_per_array": {a: str(t) for a, t in sorted(first.items())},
            "order_by_time": [a for a, _ in sorted(first.items(), key=lambda kv: kv[1])], "sourcedata_private": sds,
            "origins": {r["stem"]: r["origin_private"] for r in recs}}
    wjson_any(os.path.join(REP, "conversion_report_private.json"), priv)
    print(json.dumps({"n": nrec, "hours_lfp": hours, "rt": pub["roundtrip_all_ok"], "order": priv["order_by_time"], "simul": simul[:6]}, indent=1, default=str))
    print("FINALIZE_OK" if pub["roundtrip_all_ok"] else "FINALIZE_RT_FAIL")


if __name__ == "__main__":
    if sys.argv[1] == "convert":
        sys.exit(mode_convert(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 4, sys.argv[4] if len(sys.argv) > 4 else "all"))
    elif sys.argv[1] == "sdone":  # re-run sourcedata for single files: sdone <PARADIGM> <path relative to the _x paradigm dir> ...
        for rel in sys.argv[3:]:
            print(json.dumps(sourcedata_one((sys.argv[2], os.path.join(X, sys.argv[2] + ".zip.d", rel))), default=str)[:3000])
    elif sys.argv[1] == "finalize":
        mode_finalize()
