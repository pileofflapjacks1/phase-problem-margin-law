"""Added arms, see the end of PLAN.md.  usage: extra.py <cod folder> <out.jsonl> ID ..."""
import json, sys, zlib, numpy as np
import run

def mind(cell, O, xs, ys, same):
    """Shortest distance between atoms xs and all symmetry images of ys (own images only when same)."""
    C = np.array(cell.orth.mat.tolist()); G = np.array([(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]); m = 9.
    for n, (R, t) in enumerate(O):
        d = xs[:, None] - (ys @ R.T + t)[None]; d = d - np.round(d); r = np.linalg.norm((d[..., None, :] + G) @ C.T, axis=-1)
        if same and n == 0: r = np.where(r < 1e-6, 9, r)      # an atom and itself
        m = min(m, r.min())
    return m

def jiggle(cell, sg, atoms, rng):
    O = run.ops(sg); I = np.linalg.inv(np.array(cell.orth.mat.tolist())); X = np.array([x for _, x in atoms])
    for step in range(400):                                   # redraw the atoms that clash until none do
        if step == 0: Y = X.copy(); bad = range(len(X))
        for i in bad: v = rng.normal(size=3); Y[i] = X[i] + I @ (v / np.linalg.norm(v))
        bad = [i for i in range(len(X)) if mind(cell, O, Y[i:i+1], Y, True) < 1.2]
        if not bad: return [(e, y) for (e, _), y in zip(atoms, Y)]
    raise RuntimeError('jiggle')

def repack(cell, sg, atoms, rng):
    O = run.ops(sg); C = np.array(cell.orth.mat.tolist()); I = np.linalg.inv(C); P = np.array([x for _, x in atoms]) @ C.T
    lab = np.arange(len(P)); D = np.linalg.norm(P[:, None] - P[None], axis=-1)
    for i, j in zip(*np.nonzero(D < 1.75)): lab[lab == lab[i]] = lab[j]
    done = np.zeros((0, 3)); out = np.zeros_like(P)
    for g in sorted(set(lab), key=lambda g: -(lab == g).sum()):
        q = P[lab == g] - P[lab == g].mean(0)
        for _ in range(20000):
            Q, r = np.linalg.qr(rng.normal(size=(3, 3))); Q = Q * np.sign(np.diag(r)); Q = Q * np.linalg.det(Q)
            y = q @ Q.T @ I.T + rng.random(3)
            if mind(cell, O[1:], y, y, False) >= 1.2 and (not len(done) or mind(cell, O, y, done, False) >= 1.2): break
        else: raise RuntimeError('repack')
        done = np.vstack([done, y]); out[lab == g] = y
    return [(e, y) for (e, _), y in zip(atoms, out)]

if __name__ == '__main__':
    S = run.PhAI(); fo = open(sys.argv[2], 'a')
    for cid in sys.argv[3:]:
        cell, sg, atoms, u, refl = run.load(sys.argv[1], cid); at = [a for a in atoms if a[0] not in ('H', 'D')]
        H = run.half(cell, 2.0); _, ab, _ = run.orbit_ids(H, sg)
        for name, fn in (('jiggled', jiggle), ('repacked', repack)):
            for k in (0, 1):
                rng = np.random.default_rng([zlib.crc32((cid + name).encode()), k])
                try: x = fn(cell, sg, at, rng)
                except RuntimeError as e: print(cid, name, k, 'could not be built', flush=True); continue
                f = run.sf(H, cell, sg, x, [run.B] * len(x)); T = np.where(f >= 0, 1, -1); F = abs(f); F[ab] = 0; w = F**2 / (F**2).sum()
                r = np.array([run.rmap(c, T, F, H) for c in S(H, F, cell, rng)])
                fo.write(json.dumps(dict(id=cid, cut=2.0, arm=name + str(k), neff=round(1 / (w**2).sum(), 1), r=np.round(r, 3).tolist(), chance=0)) + '\n'); fo.flush()
