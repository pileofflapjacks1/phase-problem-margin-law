"""Load the released PhAI network and run it on batches of amplitudes."""
import os, sys, numpy as np, torch
sys.path.insert(0, os.environ.get('PHAI_CODE', 'PhAI'))
from phasing_model import PhAINeuralNetwork
W = os.environ.get('PHAI_WEIGHTS', 'PhAI_model.pth')
M = 10
HKL = np.array([(h, k, l) for h in range(-M, M+1) for k in range(M+1) for l in range(M+1)
                if (h, k, l) != (0, 0, 0) and h*h+k*k+l*l <= M*M])
IDX = (HKL[:, 0]+M, HKL[:, 1], HKL[:, 2])
# the eight permitted origins of P21/c, as sign patterns on each reflection
ORIG = np.array([(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)])
OSIGN = 1-2*((ORIG @ HKL.T) % 2)

def load():
    m = PhAINeuralNetwork(max_index=10, filters=96, kernel_size=3, cnn_depth=6, dim=1024,
                          dim_exp=2048, dim_token_exp=512, mlp_depth=8, reflections=1205)
    m.load_state_dict(torch.load(W, weights_only=True, map_location='cpu'))
    return m.eval()

def grid(v):
    g = np.zeros((len(v), 21, 11, 11), np.float32); g[:, IDX[0], IDX[1], IDX[2]] = v
    return torch.from_numpy(g)

def run(model, amp, start=None, cycles=5, batch=16):
    """amp (n,1205). start: signs (n,1205) or None for zero phases. Returns signs +1/-1."""
    out = []
    with torch.no_grad():
        for i in range(0, len(amp), batch):
            A = grid(amp[i:i+batch])
            ph = np.zeros((len(A), len(HKL))) if start is None else np.where(start[i:i+batch] > 0, 0., -180.)
            for _ in range(cycles):
                bin_ = model(A, grid(ph)).argmax(1).numpy()     # 0 -> -180, 1 -> 0
                ph = -180.+180.*bin_
            out.append(np.where(ph == 0, 1, -1))
    return np.concatenate(out)

def score(pred, true, F):
    """Amplitude-weighted fraction of signs right, best of the eight origins (random is above 0.5)."""
    w = F/np.maximum(F.sum(1, keepdims=True), 1e-12)
    return ((((pred*true)[:, None, :]*OSIGN[None]) > 0)*w[:, None, :]).sum(2).max(1)
