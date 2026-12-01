# otdr-trc-reader

Extract the reflectogram and the event table from proprietary OTDR `.trc`
trace files (header string **`AppReg Format Ex`**) on Linux/macOS/Windows,
without the vendor's Windows-only software.

Every open OTDR tool ([pyOTDR](https://github.com/sid5432/pyOTDR),
[otdrparser](https://pypi.org/project/otdrparser/),
[otdrs](https://docs.rs/crate/otdrs/latest)) reads only the Telcordia
**`.sor`** format. These `.trc` files are a different, undocumented
container, so this is a small clean-room reader for them.

## Usage

```bash
python3 -I trc_reader.py measurement1.trc measurement2.trc
```

Needs only Python 3 and `matplotlib`. For each input it writes:

- `udalosti_<name>.csv` – for **both wavelengths** (1310 and 1550 nm), the
  full table with **events and fiber sections kept separate**:
  `vlnova_delka;typ;od_km;do_km;delka_m;utlum_dB;dB_na_km;odraz_dB;uroven_dB`.
  A `udalost` row carries that event's own loss and reflectance; a `usek`
  row carries the fiber-section loss and its dB/km. These are the
  instrument's own computed values.
- `reflektogram_<name>.png` – backscatter level (dB) vs. distance (km).
  Written when a clean backscatter trace can be located (good fibers). For a
  badly faulted fiber (a break/strong reflection) the waveform may not be
  recoverable from the `.trc`; the script then skips the plot, keeps the
  event CSV, and tells you to use a `.sor` export for a pixel-accurate trace.

Your measurement files never leave your machine. `.trc` and the generated
outputs are git-ignored so you can drop them straight into a clone.

## File format (what was reverse-engineered)

- The container is a Windows COM/OLE-serialized object tree. Plain-text
  markers in it: `AppReg Format Ex`, then `OtdrFile → Fibers → Traces →
  EventTable` with per-object `CLSID`.
- Payload is split into several **zlib** streams, each starting with the
  `78 da` header. Concatenated `0x78da` bytes inside the data give false
  positives, so streams that fail to inflate are skipped.
- The **metadata stream** (the one containing `CurveLevel`) holds the
  already-computed results. Each numeric property is an IEEE-754 double
  stored in the 8 bytes **immediately before** its ASCII field name, e.g.
  `Position`, `Length`, `Loss`, `Reflectance`, `CurveLevel`. Substring
  collisions (`LossError`, `CursorAPosition`, …) are rejected by requiring
  the bytes around the name not to be letters.
- The table **alternates two kinds of record**, both of which carry a
  `Loss` field, so they must not be flattened into one list:
  an **event** (connector / splice / fiber end — has `Type` and
  `CurveLevel`; its `Loss` is the event's own loss, `Reflectance` its
  reflection) and a **fiber section** between events (only
  `Position`+`Length`+`Loss`; its `Loss` is the section attenuation, giving
  dB/km). A record is grouped from one `Position` to the next.
- Each `.trc` contains **two wavelengths** (1310 and 1550 nm) in separate
  streams; both are parsed. The wavelength is labelled from the section
  attenuation (~0.33 dB/km → 1310, ~0.18 dB/km → 1550 for G.652).
- The **trace** is `int16` little-endian in one of the large streams. It is
  located as the longest *smooth* descending run (small sample-to-sample
  steps, high values) that **ends in the noise floor** (`< 9000`) — i.e. a
  real fiber ending at its far end. The run is then extended through the
  end-of-fiber Fresnel reflection spike. Requiring the run to end in noise
  rejects leading junk and mis-stitched fragments.

### Axis calibration

Event **losses and reflectances are read verbatim** from the instrument's
own computed values, so they are exact. The two plot **axes** are derived
from stored anchors, not fitted blindly:

- X: sample index 0 = 0 m; the fiber-end sample (the backscatter minimum
  just before the end reflection) = position of the last stored event.
- Y: linear `int16 → dB` through two `CurveLevel` anchors — the first event
  (fiber start) and the last event (fiber end, taken at that same
  backscatter minimum, **not** on the reflection spike).

So event markers sit on their stored values and the overall fiber loss
matches the event table; points between anchors can differ from the
instrument display by hundredths of a dB. There is **no public spec** for
this `.trc` container, so this is a best-effort reconstruction. For a fully
instrument-accurate trace, export **`.sor`** (Telcordia SR-4731) from the
OTDR or its software and read it with
[pyOTDR](https://github.com/sid5432/pyOTDR); the event table from this
reader will still match.

## Contributing

Tested against dual-wavelength traces from one instrument. If you have
`.trc` files from another OTDR that this misreads, open an issue with the
hex header (`xxd -l 64 file.trc`) — the stream layout or field encoding may
differ.

## License

MIT
