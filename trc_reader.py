#!/usr/bin/env python3
# trc_reader.py - vytahne reflektogram a tabulku udalosti z OTDR .trc (AppReg Format Ex)
# Pouziti:  python3 -I trc_reader.py mereni1.trc
# Data zustavaji u tebe, nic se nikam neposila. Potreba: python3 + matplotlib.
import sys, os, zlib, re, struct
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

LET = set(range(65, 91)) | set(range(97, 123))

def streams(fn):
    d = open(fn, "rb").read()
    out = []
    for m in re.finditer(b"\x78\xda", d):           # 0x78da = hlavicka zlib streamu
        try:
            s = zlib.decompressobj().decompress(d[m.start():])
            if s: out.append(s)
        except zlib.error:
            pass                                     # falesny nalez uprostred dat -> preskoc
    return out

def field(buf, name):
    """Vsechny vyskyty 'name' jako double ulozeny 8 bajtu PRED nazvem (ignoruje LossError, CursorAPosition...)."""
    out = []
    nb = name.encode()
    for m in re.finditer(re.escape(nb), buf):
        p = m.start()
        if (p > 0 and buf[p-1] in LET) or (p+len(nb) < len(buf) and buf[p+len(nb)] in LET):
            continue
        try: out.append(struct.unpack("<d", buf[p-8:p])[0])
        except: pass
    return out

def _arr16(s):
    n = len(s)//2
    return list(struct.unpack("<%dh" % n, s[:n*2]))

def find_trace(st, band=(9000, 22000), maxd=400, noise=9000, endgap=80):
    """Najde reflektogram = nejdelsi HLADKY klesajici usek (male skoky, vysoke hodnoty),
    ktery KONCI padem do sumu (konec vlakna). Podminka 'konci do sumu' vyradi balast
    i nespravne pospojovane kusy. Usek nemusi zacinat na zacatku streamu. Konec se
    protahne pres odrazovou spicku az do sumu. Vraci list vzorku, nebo None kdyz zadny
    platny usek neni (napr. silne poruchene vlakno/zlom)."""
    best = None
    for s in st:
        if len(s) < 4096:
            continue
        arr = _arr16(s); n = len(arr); i = 0
        while i < n:
            if not (band[0] <= arr[i] <= band[1]):
                i += 1; continue
            j = i + 1
            while j < n and band[0] <= arr[j] <= band[1] and abs(arr[j]-arr[j-1]) <= maxd:
                j += 1
            # platny jen kdyz do 'endgap' vzorku za uskem spadne signal do sumu (konec vlakna)
            tail = arr[j:j+endgap]
            reaches_noise = any(v < noise for v in tail)
            if reaches_noise and (best is None or (j-i) > best[1]):
                k = j
                while k < n and arr[k] >= noise:      # protahni pres koncovou odrazovou spicku
                    k += 1
                best = (arr[i:k], j-i)                # (segment vcetne spicky, delka hladke casti)
            i = j
    if best is None or best[1] < 100:
        return None
    return best                                      # (segment, n_smooth)

def main(fn):
    st = streams(fn)
    meta = next(s for s in st if b"CurveLevel" in s)
    base = os.path.splitext(os.path.basename(fn))[0]

    pos  = sorted(set(round(x, 2) for x in field(meta, "Position") if 0 <= x < 4e4))
    loss = field(meta, "Loss")
    refl = field(meta, "Reflectance")
    cl   = field(meta, "CurveLevel")

    # tabulku udalosti zapis vzdy (je z pristroje, presna)
    with open(f"udalosti_{base}.csv", "w") as f:
        f.write("event;pozice_km;utlum_dB;odraz_dB;uroven_dB\n")
        g = lambda x: "" if (x == "" or x != x) else f"{x:.3f}".replace(".", ",")
        for i, p in enumerate(pos):
            f.write(f"{i};{str(round(p/1000,5)).replace('.',',')};"
                    f"{g(loss[i] if i<len(loss) else '')};"
                    f"{g(refl[i] if i<len(refl) else '')};"
                    f"{g(cl[i]   if i<len(cl)   else '')}\n")

    res = find_trace(st)
    end_m = max(pos)
    if res is None or len(cl) < 2:
        # backscatter se nevytahl (vlakno s poruchou/zlomem) -> zaskocny graf z udalosti
        if len(pos) >= 2 and len(cl) >= 2:
            kmp = [p/1000 for p in pos][:len(cl)]
            plt.figure(figsize=(11, 5))
            plt.plot(kmp, cl[:len(kmp)], "-o", color="#1565c0", lw=1.3, ms=5)
            plt.xlabel("vzdalenost [km]"); plt.ylabel("uroven zpetneho rozptylu v udalostech [dB]")
            plt.title(f"Reflektogram {base} (profil udalosti - vlakno s poruchou)")
            plt.grid(alpha=.3); plt.tight_layout(); plt.savefig(f"reflektogram_{base}.png", dpi=130)
            img = f", reflektogram_{base}.png (profil udalosti)"
        else:
            img = " (reflektogram nelze vykreslit)"
        print(f"{fn}: delka {end_m/1000:.3f} km, {len(pos)} udalosti, vlakno s poruchou  "
              f"-> udalosti_{base}.csv{img}  (presny reflektogram az z .sor exportu)")
        return
    tr, nsm = res                                      # segment vcetne koncove spicky, delka hladke casti
    N = len(tr)
    # konec vlakna = nejnizsi backscatter (dno) v hladke casti, tesne pred odrazovou spickou
    end_i = min(range(nsm), key=lambda i: tr[i])
    mps = end_m/end_i                                  # X: index 0 = 0 m, index end_i = konec vlakna
    a = (cl[0]-cl[-1])/(tr[0]-tr[end_i]); b = cl[-1]-a*tr[end_i]   # Y: kotvy z CurveLevel (start a dno pred spickou)
    km = [i*mps/1000 for i in range(N)]
    dB = [a*v+b for v in tr]
    loss_fiber = dB[0]-dB[end_i]                       # utlum konec-konec (dno, ne odrazova spicka)

    print(f"{fn}: {N} vzorku, krok {mps:.3f} m, delka {end_m/1000:.3f} km, "
          f"pokles {loss_fiber:.2f} dB, merny utlum {loss_fiber/(end_m/1000):.3f} dB/km")

    plt.figure(figsize=(11, 5))
    plt.plot(km, dB, lw=0.7, color="#1565c0")
    for p in pos: plt.axvline(p/1000, color="#c62828", ls="--", lw=0.6)
    # osa Y NEinvertovat: uroven zpetneho rozptylu klesa se vzdalenosti (utlum),
    # takze krivka prirozene klesa doprava
    plt.xlabel("vzdalenost [km]"); plt.ylabel("uroven zpetneho rozptylu [dB]")
    plt.title(f"Reflektogram {base} (kalibrovano dle ulozenych udaju)")
    plt.grid(alpha=.3); plt.tight_layout(); plt.savefig(f"reflektogram_{base}.png", dpi=130)
    print(f"  -> reflektogram_{base}.png,  udalosti_{base}.csv")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("pouziti: python3 -I trc_reader.py <soubor.trc> [dalsi.trc ...]"); sys.exit(1)
    for fn in sys.argv[1:]: main(fn)
