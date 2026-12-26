"""Run the arms of PLAN.md.  usage: run.py <solver phai|graphai|flip> <cod folder> <out.jsonl> ID ..."""
import json, os, sys, warnings, zlib
import numpy as np, gemmi, torch
warnings.filterwarnings('ignore'); torch.set_num_threads(1)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
BENCH = os.environ.get('BENCH', os.path.join(HERE, '..', 'benchmark'))
sys.path.append(BENCH)
CUTS = (2.0, 1.2); STARTS = 5; CYCLES = 10; B = 3.0
ORIG = np.array([(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)])
P21C = gemmi.SpaceGroup('P 1 21/c 1')

def load(folder, cid):
    """Structure and unique measured amplitudes, moved to the P21/c setting when needed."""
    if os.path.isdir(os.path.join(folder, 'entries')):          # benchmark folder: no hydrogens, one overall B
        m = json.load(open(os.path.join(folder, 'entries', cid, 'meta.json'))); sg = gemmi.SpaceGroup(m['space_group'])
        cell = gemmi.UnitCell(*m['cell']); x = [l.split() for l in open(os.path.join(folder, 'truth', cid + '.xyz'))]
        atoms = [(r[0], np.array(r[1:4], float)) for r in x]
        refl = {tuple(map(int, l.split()[:3])): float(l.split()[3]) for l in open(os.path.join(folder, 'entries', cid, 'd1.2.hkl'))}
        return settle(cell, sg, atoms, [.045] * len(atoms), refl)
    from build import read_reflections
    st = gemmi.read_small_structure(os.path.join(folder, cid + '.cif')); sg = st.spacegroup
    refl = {h: v[0] for h, v in read_reflections(os.path.join(folder, cid + '.hkl'), sg, st.cell).items()}
    return settle(st.cell, sg, [(s.element.name, np.array(s.fract.tolist())) for s in st.sites],
                  [(s.u_iso if s.u_iso > 0 else .05) for s in st.sites], refl)

def settle(cell, sg, atoms, u, refl):
    M = None
    if sg.hm in ('P 1 21/n 1', 'P 1 21/a 1'):       # new c along the glide (shortest choice), new a the shorter old axis left
        A = np.array(cell.orth.mat.tolist()).T; ln = lambda v: np.linalg.norm(np.array(v) @ A)
        c = min([(1, 0, 1), (-1, 0, 1)], key=ln) if sg.hm[7] == 'n' else (1, 0, 0)
        a = min([(1, 0, 0), (0, 0, 1)], key=ln) if sg.hm[7] == 'n' else (0, 0, 1)
        if np.dot(np.array(a) @ A, np.array(c) @ A) > 0: a = tuple(-v for v in a)
        M = np.array([a, (0, 1, 0), c]); M[1] *= round(np.linalg.det(M))
    if M is not None:                       # new axes = M . old axes; hkl' = M hkl; x' = M^-T x
        A = M @ np.array(cell.orth.mat.tolist()).T
        L = np.linalg.norm(A, axis=1); ang = lambda i, j: np.degrees(np.arccos(A[i] @ A[j] / L[i] / L[j]))
        cell = gemmi.UnitCell(*L, ang(1, 2), ang(0, 2), ang(0, 1))
        atoms = [(e, np.linalg.inv(M.T) @ x) for e, x in atoms]
        refl = {tuple(int(v) for v in M @ np.array(h)): f for h, f in refl.items()}; sg = P21C
    return cell, sg, atoms, u, refl

def ops(sg):
    return [(np.array(o.rot) / 24, np.array(o.tran) / 24) for o in sg.operations()]

def half(cell, d):
    """One of each Friedel pair to resolution d, in GraPhAI's convention."""
    n = [int(np.ceil(x / d)) for x in cell.parameters[:3]]
    H = np.array([(h, k, l) for h in range(-n[0], n[0]+1) for k in range(-n[1], n[1]+1) for l in range(n[2]+1)
                  if l > 0 or k < 0 or (k == 0 and h < 0)])
    return H[np.array([cell.calculate_d(list(map(int, h))) for h in H]) >= d]

def sf(H, cell, sg, atoms, bs, weight=None):
    s2 = np.array([cell.calculate_1_d2(list(map(int, h))) for h in H]) / 4
    F = np.zeros(len(H)); weight = np.ones(len(atoms)) if weight is None else weight
    O = ops(sg); ff = {e: np.array([gemmi.Element(e).it92.calculate_sf(float(s)) for s in s2]) for e in {a[0] for a in atoms}}
    for (e, x), b, w in zip(atoms, bs, weight):
        f = w * ff[e] * np.exp(-b * s2)
        for R, t in O: F += f * np.cos(2 * np.pi * (H @ (R @ x + t)))
    return F

def random_atoms(cell, sg, elements, rng, dmin=1.2):
    O = ops(sg); C = np.array(cell.orth.mat.tolist()); G = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    have = np.zeros((0, 3)); out = []
    for e in elements:
        for _ in range(20000):
            x = rng.random(3); im = np.array([R @ x + t for R, t in O])
            d = im[1:] - x; d = d - np.round(d)
            if len(have): q = have - x; d = np.vstack([d, q - np.round(q)])
            if np.linalg.norm((d[:, None] + G).reshape(-1, 3) @ C.T, axis=1).min() >= dmin: break
        else: raise RuntimeError('no room')
        have = np.vstack([have, im]); out.append((e, x))
    return out

def orbit_ids(H, sg):
    """Label symmetry-equivalent reflections; flag absences."""
    asu = gemmi.ReciprocalAsu(sg); g = sg.operations(); lab = {}; ids = []; ab = []
    for h in H:
        h = [int(v) for v in h]; k = tuple(asu.to_asu(h, g)[0]); ids.append(lab.setdefault(k, len(lab))); ab.append(g.is_systematically_absent(h))
    return np.array(ids), np.array(ab), list(lab)

def shells(d, n=20):
    o = np.argsort(-d); return [o[i:i+n] for i in range(0, len(o), n)]

def rmap(S, T, wt, H):
    """r for sign sets S (m,n) against true signs T, best origin."""
    O = 1 - 2 * ((ORIG @ H.T) % 2); w = wt ** 2 / (wt ** 2).sum()
    return ((S * T * w) @ O.T).max(1)

class PhAI:
    def __init__(s):
        import phai; s.p = phai; s.m = phai.load(); s.ix = {tuple(h): i for i, h in enumerate(phai.HKL)}
    def __call__(s, H, F, cell, rng):
        a = np.zeros(1205, np.float32); rows = []; par = []
        for h, f in zip(H, F):
            h = tuple(int(v) for v in h); g = 1
            c = h if h[1] >= 0 else (h[0], -h[1], h[2])                 # F(h,-k,l) = (-1)^(k+l) F(hkl)
            if h[1] < 0 and (h[1] + h[2]) % 2: g = -1
            i = s.ix.get(c, -1); rows.append(i); par.append(g)
            if i >= 0:
                a[i] = f
                if c[2] == 0: a[s.ix[(-c[0], c[1], 0)]] = f
        a /= a.max(); rows = np.array(rows); par = np.array(par); out = []
        A = np.repeat(a[None], STARTS, 0)
        o = np.where(rng.random((STARTS, 1205)) < .5, 1, -1); o[0] = 1
        for _ in range(CYCLES):
            o = s.p.run(s.m, A, start=o, cycles=1); out.append(np.where(rows >= 0, o[:, rows], 1) * par)
        return np.array(out).transpose(1, 0, 2)                         # starts, cycles, reflections

class Graph:
    def __init__(s, name='10-v1'):
        G = os.environ.get('GRAPHAI', 'GraPhAI-v1'); sys.path.insert(0, G)
        if not hasattr(torch.jit, 'script'): torch.jit.script = lambda f=None, *a, **k: f
        l = torch.load; torch.load = lambda *a, **k: l(*a, **{**k, 'weights_only': True})
        from inference.phase_inference import PhaseInferenceGraph
        import sample_generation.graph_generator as gg; dense = gg.to_dense_adj   # the two large lattices are not needed below 10 A
        if name == '10-v1': gg.to_dense_adj = lambda e: dense(e) if e.max() < 6000 else None
        mi = 9 if name == '10-v1' else 19
        s.m = PhaseInferenceGraph(name, edge_architecture='lattice', max_index=mi, max_radius=mi, complete=True, max_d_star=1.0, norm=None)
    def __call__(s, H, F, cell, rng):
        F = np.maximum(F / F.max(), 1e-8)
        g = s.m.data_gen.generate([torch.tensor(cell.parameters, dtype=torch.float32)], Fabs_in=torch.tensor(F, dtype=torch.float32),
                                  H_in=torch.tensor(H, dtype=torch.float32))
        pos = {tuple(int(v) for v in h): i for i, h in enumerate(g.pos.numpy())}
        rows = np.array([pos.get(tuple(int(v) for v in h), -1) for h in H]); out = []
        for k in range(STARTS):
            ph = torch.zeros(len(g.x)) if k == 0 else torch.tensor(rng.random(len(g.x)), dtype=torch.float32); c = []
            x0 = g.x.clone()
            for _ in range(CYCLES):
                g.x = x0.clone(); s.m._phasing_from_graph(g, ph, 1); ph = g.prev_phase
                p = ph.numpy().ravel(); c.append(np.where(rows >= 0, np.where(p[rows] > 0, -1, 1), 1))
            out.append(c)
        return np.array(out)

class Flip:
    """Charge flipping on the whole sphere, then nearest sign after moving the map onto an inversion centre."""
    def __call__(s, H, F, cell, rng):
        from baseline_charge_flipping import normalise, flip
        full = np.vstack([H, -H, [[0, 0, 0]]]); amp = np.concatenate([F, F, [0.]])
        nz = np.any(full != 0, 1); E = np.zeros(len(full)); E[nz] = normalise(full[nz], amp[nz], cell); out = []
        for _ in range(STARTS):
            _, rho = flip(full, E, rng); f = np.fft.fftn(rho); G = rho.shape[0]
            P = f[tuple((H % G).T)] ; P = P / np.maximum(abs(P), 1e-12)
            # inversion centre at c: P = s exp(-2 pi i h c); P^2 = exp(-4 pi i h c). find 2c by FFT
            g = np.zeros((G, G, G), complex); w = F ** 2; g[tuple((H % G).T)] = w * P ** 2; g[tuple((-H % G).T)] = w * np.conj(P ** 2)
            t = np.array(np.unravel_index(np.argmax(np.fft.fftn(np.conj(g)).real), g.shape)) / G / 2
            out.append([np.where((P * np.exp(2j * np.pi * (H @ t))).real >= 0, 1, -1)])
        return np.array(out)

def cases(cid, folder, cut):
    cell, sg, atoms, u, refl = load(folder, cid)
    seed = zlib.crc32(cid.encode()); H = half(cell, cut); ids, ab, keys = orbit_ids(H, sg)
    d = np.array([cell.calculate_d(list(map(int, h))) for h in H])
    asu = gemmi.ReciprocalAsu(sg); g = sg.operations(); m = {}
    for h, f in refl.items(): m[tuple(asu.to_asu(list(h), g)[0])] = np.sqrt(max(f, 0))
    Fo = np.array([m.get(keys[i], 0.) for i in ids]); Fo[ab] = 0
    T = np.sign(sf(H, cell, sg, atoms, [8 * np.pi ** 2 * v for v in u])); T[T == 0] = 1
    heavy = [a for a in atoms if a[0] not in ('H', 'D')]
    ok = ~ab & (Fo > 0); uq = np.array([np.flatnonzero(ids == i)[0] for i in sorted(set(ids[ok]))])
    rng = np.random.default_rng(seed); sh = Fo.copy(); fl = Fo.copy()
    for s in shells(d[uq]):
        q = uq[s]; new = Fo[rng.permutation(q)]
        for i, v in zip(q, new): sh[ids == ids[i]] = v
        fl[np.isin(ids, ids[q])] = np.sqrt((Fo[q] ** 2).mean())
    yield 'measured', cell, sg, H, Fo, T, Fo, len(heavy)
    yield 'shuffled', cell, sg, H, sh, T, Fo, len(heavy)
    yield 'flat', cell, sg, H, fl, T, Fo, len(heavy)
    def syn(at, wt=None):
        f = sf(H, cell, sg, at, [B] * len(at), wt); s = np.where(f >= 0, 1, -1); a = abs(f); a[ab] = 0; return a, s
    a, s = syn(heavy); yield 'calc', cell, sg, H, a, s, a, len(heavy)
    for k in (0, 1):
        rng = np.random.default_rng([seed, k]); at = random_atoms(cell, sg, [e for e, _ in heavy], rng)
        a, s = syn(at); yield 'random%d' % k, cell, sg, H, a, s, a, len(heavy)
    a, s = syn(at, np.where(np.arange(len(at)) % 2, -1, 1)); yield 'negative', cell, sg, H, a, s, a, len(heavy)

if __name__ == '__main__':
    which, folder, out = sys.argv[1:4]
    solver = {'phai': PhAI, 'graphai': Graph, 'flip': Flip}[which]() if which != 'graphai20' else Graph('20-v1-B')
    done = set()
    if os.path.exists(out): done = {(j['id'], j['cut'], j['arm']) for j in map(json.loads, open(out))}
    with open(out, 'a') as fo:
        for cid in sys.argv[4:]:
            for cut in CUTS:
                for arm, cell, sg, H, F, T, W, n in cases(cid, folder, cut):
                    if (cid, cut, arm) in done: continue
                    rng = np.random.default_rng([zlib.crc32((cid + arm).encode()), int(cut * 10)])
                    S = solver(H, F, cell, rng); r = np.array([rmap(c, T, W, H) for c in S])
                    if arm == 'negative': r = np.maximum(r, np.array([rmap(-c, T, W, H) for c in S]))
                    ids, _, _ = orbit_ids(H, sg)                         # chance: random signs with the right symmetry
                    par = np.ones(len(H))
                    if sg.number == 14: par = np.where((H[:, 1] < 0) & ((H[:, 1] + H[:, 2]) % 2 == 1), -1, 1)
                    ch = rmap(np.where(rng.random((50, ids.max() + 1)) < .5, 1, -1)[:, ids] * par, T, W, H).max()
                    fo.write(json.dumps(dict(id=cid, cut=cut, arm=arm, sg=sg.hm, n_atoms=n, amax=round(max(cell.parameters[:3]), 2), n_ref=len(H),
                             r=np.round(r, 3).tolist(), chance=round(float(ch), 3))) + '\n'); fo.flush()
