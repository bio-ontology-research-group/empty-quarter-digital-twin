"""Proteome growth-temperature inference, architecture after doi:10.3389/fgene.2026.1874451.
Training: 400 epochs maximum, Adam, three seeds, five genus-held-out folds.
"""
import os
import numpy as np

def standardise(A, mu=None, sd=None):
    if mu is None:
        mu, sd = A.mean(axis=0), A.std(axis=0)
    sd = np.where(sd == 0, 1.0, sd)
    return (A - mu) / sd, mu, sd

class MLP:
    """Feed-forward regressor, architecture and training schedule after the Frontiers in Genetics
    2026 OGT paper: hidden layers 128-64-32-16, ReLU, linear output, he-normal initialisation,
    Adam, early stopping on a held-out slice of the training fold."""

    def __init__(self, n_in, hidden=(128, 64, 32, 16), seed=0):
        rng = np.random.default_rng(seed)
        sizes = [n_in, *hidden, 1]
        self.W = [rng.normal(0, np.sqrt(2.0 / sizes[i]), (sizes[i], sizes[i + 1]))
                  for i in range(len(sizes) - 1)]
        self.b = [np.zeros(sizes[i + 1]) for i in range(len(sizes) - 1)]
        self.nl = len(self.W)

    def forward(self, X):
        acts = [X]
        h = X
        for i in range(self.nl):
            z = h @ self.W[i] + self.b[i]
            h = np.maximum(z, 0.0) if i < self.nl - 1 else z
            acts.append(h)
        return acts

    def predict(self, X):
        return self.forward(X)[-1].ravel()

    def fit(self, X, y, epochs=None, batch=64, lr=1e-3, patience=30, val_frac=0.15, seed=0):
        # OGT_EPOCHS exists so the code paths can be exercised in a minute before a real run.
        # Leave it unset for anything whose numbers are quoted.
        epochs = epochs if epochs is not None else int(os.environ.get("OGT_EPOCHS", "400"))
        rng = np.random.default_rng(seed)
        n = len(y)
        idx = rng.permutation(n)
        nval = max(1, int(n * val_frac))
        vi, ti = idx[:nval], idx[nval:]
        Xt, yt, Xv, yv = X[ti], y[ti], X[vi], y[vi]
        mW = [np.zeros_like(w) for w in self.W]
        vW = [np.zeros_like(w) for w in self.W]
        mb = [np.zeros_like(b) for b in self.b]
        vb = [np.zeros_like(b) for b in self.b]
        b1, b2, eps = 0.9, 0.999, 1e-8
        step = 0
        best = (np.inf, None)
        bad = 0
        for ep in range(epochs):
            order = rng.permutation(len(yt))
            for s in range(0, len(order), batch):
                sel = order[s:s + batch]
                xb, yb = Xt[sel], yt[sel]
                acts = self.forward(xb)
                m = len(sel)
                delta = (acts[-1].ravel() - yb).reshape(-1, 1) * (2.0 / m)
                # Adam's time index counts minibatches. Every parameter's moments
                # receive exactly one update at this time, regardless of layer.
                step += 1
                for i in range(self.nl - 1, -1, -1):
                    gW = acts[i].T @ delta
                    gb = delta.sum(axis=0)
                    if i > 0:
                        delta = (delta @ self.W[i].T) * (acts[i] > 0)
                    for arr, g, mm, vv in ((self.W, gW, mW, vW), (self.b, gb, mb, vb)):
                        mm[i] = b1 * mm[i] + (1 - b1) * g
                        vv[i] = b2 * vv[i] + (1 - b2) * g * g
                        mhat = mm[i] / (1 - b1 ** step)
                        vhat = vv[i] / (1 - b2 ** step)
                        arr[i] -= lr * mhat / (np.sqrt(vhat) + eps)
            vloss = float(np.mean((self.predict(Xv) - yv) ** 2))
            if vloss < best[0] - 1e-4:
                best = (vloss, ([w.copy() for w in self.W], [b.copy() for b in self.b]))
                bad = 0
            else:
                bad += 1
                if bad >= patience:
                    break
        if best[1] is not None:
            self.W, self.b = best[1]
        return self

def genus_folds(genus, k=5, seed=0):
    rng = np.random.default_rng(seed)
    uniq = np.unique(genus)
    assign = {g: i % k for i, g in enumerate(rng.permutation(uniq))}
    return np.array([assign[g] for g in genus])

def cv_mlp(X, y, fold, k=5, seeds=(0, 1, 2)):
    """Three seeds per fold, averaged, because a network of this size has real seed variance and
    the Frontiers paper reports the same precaution."""
    pred = np.full(len(y), np.nan)
    for f in range(k):
        tr, te = fold != f, fold == f
        if te.sum() == 0 or tr.sum() < 50:
            continue
        Xtr, mu, sd = standardise(X[tr])
        Xte, _, _ = standardise(X[te], mu, sd)
        acc = np.zeros(te.sum())
        for s in seeds:
            print(f"[OGT] network fold {f+1}/{k}, seed {s}", flush=True)
            acc += MLP(Xtr.shape[1], seed=s).fit(Xtr, y[tr], seed=s).predict(Xte)
        pred[te] = acc / len(seeds)
    return pred
