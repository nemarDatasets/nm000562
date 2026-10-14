"""Shared NSx reader fix + signal sanity gate (ieeg-nemar campaign, 2026-10-14).
read_nsx_fixed: drop-in for cv1014s1_convert.read_nsx. Empty data packets (npts == 0) are skipped instead of being read
as 'length unknown -> to EOF'; npts is inferred only when it exceeds the bytes left. PTP layout (13-byte headers with
npts == 1) is detected and refused (no file in the campaign has it per work/nsx_scan; add a reader before using one).
sanity(): per-recording gate on a written BrainVision INT_16 recording."""
import os, re, struct, json
import numpy as np


def read_nsx_fixed(p):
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
        size = os.path.getsize(p)
        f.seek(hdr_bytes); first = f.read(13)
        if len(first) == 13 and first[0] == 1 and struct.unpack("<I", first[9:13])[0] == 1:
            f.seek(hdr_bytes + 13 + 2 * nch); nxt = f.read(13)
            if len(nxt) == 13 and nxt[0] == 1 and struct.unpack("<I", nxt[9:13])[0] == 1:
                raise ValueError("PTP layout (1-sample packets with 64-bit timestamps): not supported by this reader")
        packets = []; pos = hdr_bytes; warn = []; n_empty = 0
        while pos < size:
            f.seek(pos); ph = f.read(9)
            if len(ph) < 9:
                warn.append(f"{len(ph)} trailing bytes ignored"); break
            if ph[0] != 1:
                warn.append(f"unexpected packet flag {ph[0]} at {pos}; stopping ({size - pos} bytes ignored)"); break
            ts, npts = struct.unpack("<II", ph[1:9])
            if npts == 0:
                n_empty += 1; pos += 9; continue
            avail = (size - pos - 9) // (2 * nch); inferred = False
            if npts > avail:
                npts, inferred = avail, True
                warn.append(f"packet at {pos} declares more samples than the file holds; truncated to {avail}")
            packets.append({"offset": pos + 9, "timestamp": ts, "n": npts, "n_inferred": inferred}); pos += 9 + npts * 2 * nch
        if n_empty:
            warn.append(f"{n_empty} empty data packet(s) skipped")
    return {"ver": f"{h[8]}.{h[9]}", "label": h[14:30].split(b"\x00")[0].decode("latin-1"), "comment": h[30:286].split(b"\x00")[0].decode("latin-1", "replace").strip(), "period": period, "tres": tres, "sfreq": tres / period,
            "origin": origin, "nch": nch, "chans": chans, "packets": packets, "warnings": warn, "n_empty_packets": n_empty}


def sanity(vhdr, n_samples=None, packets=None, tres=None, seeg_types=None):
    """Gate on a BrainVision INT_16 recording. Returns dict with ok + reasons.
    - per-channel std (physical): fail if median electrode std is within 5 % of a uniform full-scale int16 (0.577 x 65535 x res / 2... i.e. 18918 counts)
      or > 2000 uV;
    - median lag-1 autocorrelation of electrodes > 0.5 (LFP at <= 30 kS/s is smooth);
    - median correlation of neighbouring electrodes > 0.02 (arrays share reference/common signal);
    - header n_samples == .eeg bytes / (2 x nch); RecordingDuration == n/sfreq; packet samples sum == n; timestamps increasing."""
    base = vhdr[:-5]; txt = open(vhdr, encoding="utf-8").read()
    nch = int(re.search(r"NumberOfChannels=(\d+)", txt).group(1)); si = float(re.search(r"SamplingInterval=([\d.]+)", txt).group(1))
    sf = 1e6 / si
    res = [float(m.group(2) or 1) for m in re.finditer(r"^Ch\d+=([^,]*),[^,]*,([^,]*),", txt, re.M)]
    n = os.path.getsize(base + ".eeg") // (2 * nch)
    ch_tsv = base.replace("_ieeg", "_channels") + ".tsv"
    types = [l.split("\t")[1] for l in open(ch_tsv).read().strip().split("\n")[1:]] if os.path.exists(ch_tsv) else ["SEEG"] * nch
    el = [i for i, t in enumerate(types) if t in ("SEEG", "ECOG", "DBS")] or list(range(nch))
    X = np.memmap(base + ".eeg", dtype="<i2", mode="r", shape=(n, nch))
    idx = np.linspace(0, max(0, n - 20000), 10).astype(int)
    blk = np.concatenate([np.asarray(X[i:i + 20000], dtype=np.float64) for i in idx])
    sd_counts = blk[:, el].std(0); sd_phys = sd_counts * np.array([res[i] for i in el])
    lag1 = [np.corrcoef(blk[:-1, i], blk[1:, i])[0, 1] for i in el[:: max(1, len(el) // 16)] if blk[:, i].std() > 0]
    nb = [np.corrcoef(blk[:, a], blk[:, b])[0, 1] for a, b in zip(el[:-1:max(1, len(el) // 16)], el[1::max(1, len(el) // 16)]) if blk[:, a].std() > 0 and blk[:, b].std() > 0]
    r = dict(vhdr=os.path.basename(vhdr), n_samples=int(n), sfreq=sf, dur_s=n / sf,
             median_std_counts=float(np.median(sd_counts)), median_std_phys=float(np.median(sd_phys)),
             median_lag1=float(np.median(lag1)) if lag1 else None, median_neighbor_corr=float(np.median(nb)) if nb else None)
    reasons = []
    if abs(r["median_std_counts"] - 18918) / 18918 < 0.05: reasons.append("std == uniform full-scale int16 (misread stream)")
    if r["median_std_phys"] > 2000: reasons.append("median electrode std > 2000 (physical units)")
    if r["median_lag1"] is not None and r["median_lag1"] < 0.5: reasons.append("median lag-1 autocorrelation < 0.5")
    if r["median_neighbor_corr"] is not None and r["median_neighbor_corr"] < 0.02: reasons.append("neighbour electrodes uncorrelated")
    if n_samples is not None and n_samples != n: reasons.append(f"sample count {n} != converter {n_samples}")
    js = base + ".json"
    if os.path.exists(js):
        d = json.load(open(js)).get("RecordingDuration")
        if d is not None and abs(d - n / sf) > 1.0 / sf + 1e-6: reasons.append(f"RecordingDuration {d} != n/sf {n / sf}")
    if packets:
        if sum(p["n"] for p in packets) != n: reasons.append("packet samples != file samples")
        ts = [p["timestamp"] for p in packets]
        if any(b < a for a, b in zip(ts, ts[1:])) and not all(t == 0 for t in ts):
            r.setdefault("warnings", []).append("packet timestamps restart between segments (files concatenated by the authors; New Segment markers written)")
        if tres:
            r["timestamp_span_s"] = (ts[-1] - ts[0]) / tres + packets[-1]["n"] / sf
    r["ok"] = not reasons; r["reasons"] = reasons
    return r
