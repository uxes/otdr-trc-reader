#!/usr/bin/env python3
# trc_reader.py - read OTDR .trc (AppReg Format Ex): event + fiber-section table
#                 for both wavelengths (1310 and 1550 nm) + reflectogram.
# Usage:  python3 -I trc_reader.py mereni1.trc [more.trc ...]
#         python3 -I trc_reader.py --pair sideA.trc sideB.trc
# Your data stays local, nothing is uploaded. Needs: python3 + matplotlib.
#
# NOTE: the instrument stores the table as ALTERNATING records:
#   an EVENT (connector/splice/end) and a fiber SECTION between events.
#   BOTH carry a 'Loss' field, so they must not be flattened into one list:
#   - for an EVENT, 'Loss' is that event's own loss and 'Reflectance' its reflection
#   - for a SECTION, 'Loss' is the fiber attenuation over 'Length' (-> dB/km)
import sys, os, zlib, re, struct
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

LET = set(range(65, 91)) | set(range(97, 123))
NAN = float("nan")

def streams(fn):
    d = open(fn, "rb").read()
    out = []
    for m in re.finditer(b"\x78\xda", d):           # 0x78da = zlib stream header
        try:
            s = zlib.decompressobj().decompress(d[m.start():])
            if s: out.append(s)
        except zlib.error:
            pass                                     # false match inside data -> skip
    return out

def _dbl_before(buf, name):
    """Occurrences of 'name' as (offset, 8-byte double stored right before the name);
    rejects substring hits like LossError, CursorAPosition, ..."""
    nb = name.encode(); out = []
    for m in re.finditer(re.escape(nb), buf):
        p = m.start()
        if (p > 0 and buf[p-1] in LET) or (p+len(nb) < len(buf) and buf[p+len(nb)] in LET):
            continue
        try: out.append((p, struct.unpack("<d", buf[p-8:p])[0]))
        except: pass
    return out

def records(buf):
    """Split a metadata stream into records. A new record starts at a 'Position' field.
    A record is an EVENT if it has 'CurveLevel' or 'Type', otherwise a fiber SECTION."""
    FIELDS = ("Position", "Length", "Loss", "Reflectance", "CurveLevel", "Type")
    allf = []
    for k in FIELDS:
        for p, v in _dbl_before(buf, k):
            allf.append((p, k, v))
    allf.sort()
    recs = []; cur = None
    for p, k, v in allf:
        if k == "Position":
            if cur: recs.append(cur)
            cur = {"Position": v}
        elif cur is not None and k not in cur:
            cur[k] = v
    if cur: recs.append(cur)
    for r in recs:
        r["is_event"] = ("CurveLevel" in r) or ("Type" in r)
    return recs

def _nominal_wavelengths(buf):
    """Nominal wavelengths [nm] in stored order (e.g. [1310, 1550])."""
    out = []
    for _, v in _dbl_before(buf, "NominalWavelength"):
        nm = round(v*1e9)
        if 600 < nm < 1700 and nm not in out:
            out.append(nm)
    return out

def _trim_after_end(recs):
    """Drop everything past the fiber end: a section without a valid Loss (e.g. a
    'ghost' after a strong reflection) and any events beyond it do not belong to the link."""
    out = []
    for r in recs:
        if not r["is_event"] and not (r.get("Loss") == r.get("Loss") and "Loss" in r):
            break
        out.append(r)
    return out

def wl_tables(st):
    """Return a list of (label, recs), one per wavelength.
    Streams are JOINED first: a table may cross a 32 kB stream boundary (otherwise the
    end of the link gets cut off). Tables are separated by the 'EventTable' marker.
    Wavelength comes from NominalWavelength (table order = wavelength order); the dB/km
    estimate is only a fallback."""
    buf = b"".join(st)
    marks = [m.start() for m in re.finditer(b"EventTable", buf)] + [len(buf)]
    wls = _nominal_wavelengths(buf)
    tabs = []; seen = set()
    for a, b in zip(marks, marks[1:]):
        recs = records(buf[a:b])
        evs = [r for r in recs if r["is_event"]]
        secs = [r for r in recs if not r["is_event"]]
        if len(evs) < 2 or len(secs) < 1:
            continue
        key = tuple(round(r["Position"], 1) for r in evs) + \
              tuple(round(r.get("Loss", 0) or 0, 3) for r in secs)
        if key in seen:
            continue
        seen.add(key)
        tabs.append(recs)
    out = []
    for i, recs in enumerate(tabs):
        if len(wls) == len(tabs):
            label = f"{wls[i]} nm"
        else:
            secs = [r for r in _trim_after_end(recs) if not r["is_event"] and r.get("Length", 0) > 100]
            akm = [r["Loss"]/(r["Length"]/1000.0) for r in secs]
            mean = sum(akm)/len(akm) if akm else 0
            label = ("1550 nm" if mean < 0.25 else "1310 nm") + " (est.)"
        out.append((label, recs))
    return out

def read_traces(st):
    """Reflectogram arrays, one per wavelength, in stored order.
    Each trace is a typed record placed right after the 'InjectionLevel' field:
    [record type = 2 (array)][byte size][offset] then uint16 LE samples.
    Level in dB = sample / 1000 (same relative scale as the instrument display;
    it lines up with the event steps and CurveLevel to within a few tenths of a dB).
    Sample spacing dx = c / (2 * Ior) * SamplingPeriod, with Ior read from the file."""
    buf = b"".join(st)
    ior = [v for _, v in _dbl_before(buf, "Ior") if 1.3 < v < 1.6]
    ior = ior[0] if ior else 1.4677
    out = []
    for m in re.finditer(b"InjectionLevel\x00", buf):
        p = m.end()
        typ, size = struct.unpack("<II", buf[p+4:p+12])
        if typ != 2 or size < 1000:
            continue
        n = size // 2
        samples = struct.unpack("<%dH" % n, buf[p+16:p+16+2*n])
        sp = [v for q, v in _dbl_before(buf[:p], "SamplingPeriod")]
        sp = sp[-1] if sp else 1.25e-8
        dx = 299792458.0 / (2*ior) * sp
        out.append((dx, [v/1000.0 for v in samples]))
    return out

def write_csv(base, tables):
    """CSV with events and sections for every wavelength (the instrument's own values)."""
    num = lambda x: "" if (x is None or x != x) else f"{x:.3f}"
    with open(f"events_{base}.csv", "w") as f:
        f.write("wavelength;type;from_km;to_km;length_m;loss_dB;dB_per_km;reflectance_dB;level_dB\n")
        for label, recs in tables:
            for r in recs:
                pos = r["Position"]; ln = r.get("Length", NAN)
                if r["is_event"]:
                    f.write(f"{label};event;{num(pos/1000)};;{num(ln)};"
                            f"{num(r.get('Loss'))};;{num(r.get('Reflectance'))};{num(r.get('CurveLevel'))}\n")
                else:
                    loss = r.get("Loss"); dbkm = (loss/(ln/1000)) if (ln and loss==loss) else None
                    f.write(f"{label};section;{num(pos/1000)};{num((pos+ln)/1000)};{num(ln)};"
                            f"{num(loss)};{num(dbkm)};;\n")

def summarize(label, recs):
    recs = _trim_after_end(recs)
    secs = [r for r in recs if not r["is_event"] and r.get("Length",0) > 100]
    evs  = [r for r in recs if r["is_event"]]
    length = sum(r["Length"] for r in secs)/1000.0
    fib = sum(r["Loss"] for r in secs if r.get("Loss")==r.get("Loss"))
    akm = fib/length if length else 0
    return f"{label}: length {length:.3f} km, fiber attenuation {akm:.3f} dB/km, {len(evs)} events"

def main(fn):
    st = streams(fn)
    base = os.path.splitext(os.path.basename(fn))[0]
    tables = wl_tables(st)
    if not tables:
        print(f"{fn}: could not read the event table"); return
    write_csv(base, tables)
    for label, recs in tables:
        print(f"{fn}  {summarize(label, recs)}")

    # reflectogram: real stored trace for every wavelength
    trs = read_traces(st)
    if not trs:
        print(f"  -> events_{base}.csv  (no trace array found)"); return
    ends = [r["Position"] for _, recs in tables for r in _trim_after_end(recs) if r["is_event"]]
    allpos = [r["Position"] for _, recs in tables for r in recs if r["is_event"]]
    xmax = (max(allpos) if allpos else max(ends)) / 1000 * 1.06 + 0.5
    colors = ("#1565c0", "#c62828", "#2e7d32", "#6a1b9a")
    plt.figure(figsize=(11, 5))
    for k, (dx, dB) in enumerate(trs):
        lbl = tables[k][0] if k < len(tables) else f"trace {k}"
        n = min(len(dB), int(xmax*1000/dx))
        plt.plot([i*dx/1000 for i in range(n)], dB[:n], lw=0.7, color=colors[k % 4], label=lbl)
    for p in [r["Position"] for r in tables[0][1] if r["is_event"]]:
        plt.axvline(p/1000, color="#777", ls=":", lw=0.8)
    plt.xlim(-0.2, xmax)
    plt.xlabel("distance [km]"); plt.ylabel("backscatter level [dB]")
    plt.title(f"Reflectogram {base}")
    plt.grid(alpha=.3); plt.legend(); plt.tight_layout(); plt.savefig(f"reflectogram_{base}.png", dpi=130)
    plt.close()
    print(f"  -> events_{base}.csv, reflectogram_{base}.png")

def _table(fn, want="1310 nm"):
    st = streams(fn)
    for lbl, recs in wl_tables(st):
        if lbl == want:
            return recs
    return None

def pair_check(fnA, fnB, want="1310 nm"):
    """Bidirectional check: the same link measured from both ends.
    Mind the launch fiber: it is measured from both sides, so the link is NOT simply
    mirrored about the total length. If both measurements share an equally long first
    section (+-30 m) it is treated as launch fiber and positions are re-based onto link
    coordinates:  A: x = pos - launchA,  B: x = link_length - (pos - launchB)."""
    A, B = _table(fnA, want), _table(fnB, want)
    if not A or not B:
        print(f"cannot run bidirectional check (missing {want} table)"); return
    A, B = _trim_after_end(A), _trim_after_end(B)
    secA = [r for r in A if not r["is_event"] and r.get("Length",0) > 100]
    secB = [r for r in B if not r["is_event"] and r.get("Length",0) > 100]
    endA = max(r["Position"] for r in A if r["is_event"])/1000
    endB = max(r["Position"] for r in B if r["is_event"])/1000
    lA, lB = secA[0]["Length"]/1000, secB[0]["Length"]/1000
    launch = abs(lA - lB) < 0.03
    if not launch: lA = lB = 0.0
    route = endA - lA
    print(f"\n=== Bidirectional check {want}:  {os.path.basename(fnA)} (A) vs {os.path.basename(fnB)} (B) ===")
    print(f"launch fiber: {'yes, %.3f / %.3f km' % (lA, lB) if launch else 'not detected'}; link length {route:.3f} km")
    print("fiber-section attenuation [dB/km]:")
    print("  A:", ", ".join(f"{r['Loss']/(r['Length']/1000):.3f}" for r in secA))
    print("  B:", ", ".join(f"{r['Loss']/(r['Length']/1000):.3f}" for r in secB))
    evA = [(r["Position"]/1000 - lA, r["Loss"]) for r in A if r["is_event"] and r.get("Loss")==r.get("Loss") and "Loss" in r]
    evB = [(route - (r["Position"]/1000 - lB), r["Loss"]) for r in B if r["is_event"] and r.get("Loss")==r.get("Loss") and "Loss" in r]
    print("splices (position along link from side A) - loss each direction and the average:")
    print("  pos[km]      A[dB]   B[dB]   avg[dB]")
    usedB = set()
    for pa, la in evA:
        j = min(range(len(evB)), key=lambda k: abs(evB[k][0]-pa)) if evB else None
        if j is not None and abs(evB[j][0]-pa) < 0.1:
            usedB.add(j); lb = evB[j][1]
            print(f"  {pa:8.3f}   {la:5.3f}   {lb:5.3f}   {(la+lb)/2:6.3f}")
        else:
            print(f"  {pa:8.3f}   {la:5.3f}       -        -   (A only, e.g. launch-fiber joint)")
    for j, (pb, lb) in enumerate(evB):
        if j not in usedB:
            print(f"  {pb:8.3f}       -   {lb:5.3f}        -   (B only, e.g. launch-fiber joint)")

if __name__ == "__main__":
    args = sys.argv[1:]
    if len(args) >= 3 and args[0] == "--pair":
        pair_check(args[1], args[2])                  # python3 -I trc_reader.py --pair A.trc B.trc
    elif args:
        for fn in args: main(fn)
    else:
        print("usage:\n  python3 -I trc_reader.py <file.trc> [more.trc ...]\n"
              "  python3 -I trc_reader.py --pair <sideA.trc> <sideB.trc>")
