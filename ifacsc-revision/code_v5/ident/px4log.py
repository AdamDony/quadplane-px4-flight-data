"""Reader for the legacy PX4 sdlog2 binary format (.px4log): FMT-described messages, TIME messages give the time base."""
import struct, numpy as np
HEAD = b"\xa3\x95"
CH = {'b': ('b', 1), 'B': ('B', 1), 'h': ('h', 1), 'H': ('H', 1), 'i': ('i', 1), 'I': ('I', 1), 'f': ('f', 1), 'n': ('4s', None), 'N': ('16s', None), 'Z': ('64s', None),
      'c': ('h', 0.01), 'C': ('H', 0.01), 'e': ('i', 0.01), 'E': ('I', 0.01), 'L': ('i', 1e-7), 'M': ('B', 1), 'q': ('q', 1), 'Q': ('Q', 1)}
def read(path, keep=None):
    """returns {name: {label: np.array, 't': seconds}}; keep = set of message names to keep (None = all)"""
    data = open(path, 'rb').read(); n = len(data); i = 0
    fmts = {0x80: ('FMT', 89, struct.Struct('<BB4s16s64s'), None, None)}; rows = {}; t_us = None; bad = 0
    while i + 3 <= n:
        if data[i] != 0xA3 or data[i + 1] != 0x95:
            j = data.find(HEAD, i + 1)
            if j < 0: break
            bad += 1; i = j; continue
        typ = data[i + 2]; f = fmts.get(typ)
        if f is None:
            j = data.find(HEAD, i + 1)
            if j < 0: break
            bad += 1; i = j; continue
        name, length, st, labels, scales = f
        if i + length > n: break
        vals = st.unpack_from(data, i + 3)
        if typ == 0x80:
            ftyp, flen, fname, fform, flab = vals; fname = fname.rstrip(b'\0').decode(errors='ignore'); fform = fform.rstrip(b'\0').decode(errors='ignore')
            flab = flab.rstrip(b'\0').decode(errors='ignore').split(',')
            try:
                spec = '<' + ''.join(CH[c][0] for c in fform); sc = [CH[c][1] for c in fform]
                fmts[ftyp] = (fname, flen, struct.Struct(spec), flab, sc)
            except KeyError: pass
        else:
            if name == 'TIME': t_us = vals[0]
            if keep is None or name in keep or name == 'TIME':
                rows.setdefault(name, []).append((t_us,) + vals)
        i += length
    out = {}
    for name, rr in rows.items():
        fl = [f for f in fmts.values() if f[0] == name][0]; labels, sc = fl[3], fl[4]; d = {}
        tt = np.array([r[0] if r[0] is not None else np.nan for r in rr], float); d['t'] = tt * 1e-6
        for k, lab in enumerate(labels):
            col = [r[k + 1] for r in rr]
            if sc[k] is None: d[lab] = [c.rstrip(b'\0').decode(errors='ignore') for c in col]
            else: d[lab] = np.array(col, float) * sc[k]
        out[name] = d
    out['_meta'] = dict(bytes=n, resync=bad, formats=sorted(f[0] for f in fmts.values()))
    return out
