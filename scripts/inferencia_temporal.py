"""Pruebas del global para prefijos y eventos aislados, y PMF por lotes.

Sólo acelera operaciones: ventanas originales de dos bins, prueba binomial
exacta de la cruzada y distribución de todos los shuffles del residual.
"""
import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
from scipy.stats import binom
LAGS = np.arange(-5, 6)
BIN_S = .02
from correlacion_residual_comparable import bloques, permutaciones, covarianza_residual


class CruzadaAcumulativa:
    """Estado de un prefijo; crear una instancia nueva para un evento aislado."""
    def __init__(self, pieces):
        self.pieces = pieces
        self.n = pieces[0].shape[1]
        self.i, self.j = np.triu_indices(self.n, 1)
        self.counts = np.zeros((len(LAGS), len(pieces)), int)
        self.stats = [dict(K=np.zeros(len(self.i), np.int64), delta=np.zeros(len(self.i), np.int64),
                           prod=np.zeros(len(self.i), np.int64), a=np.zeros(self.n, np.int64),
                           b=np.zeros(self.n, np.int64), T=0) for _ in LAGS]

    def calculate(self, lengths):
        tri = self.i, self.j
        results = []
        for k, lag in enumerate(LAGS):
            s = self.stats[k]
            for event, (X, length) in enumerate(zip(self.pieces, lengths)):
                starts = np.arange(0, length-1, 2)
                starts = starts[(starts-lag >= 0) & (starts+1-lag < length)]
                old = self.counts[k, event]
                if len(starts) < old:
                    raise ValueError('La exposición debe crecer')
                self.counts[k, event] = len(starts)
                starts = starts[old:]
                if not len(starts):
                    continue
                a0, a1 = X[starts-lag].astype(np.float32), X[starts+1-lag].astype(np.float32)
                b0, b1 = X[starts].astype(np.float32), X[starts+1].astype(np.float32)
                za, zb, sa, sb = a0-a1, b0-b1, a0+a1, b0+b1
                s['K'] += np.rint((np.abs(za).T@np.abs(zb))[tri]).astype(np.int64)
                s['delta'] += np.rint((za.T@zb)[tri]).astype(np.int64)
                s['prod'] += np.rint((sa.T@sb)[tri]).astype(np.int64)
                s['a'] += sa.sum(0, dtype=np.int64); s['b'] += sb.sum(0, dtype=np.int64)
                s['T'] += 2*len(starts)
            p, r = np.ones(len(self.i)), np.zeros(len(self.i))
            if s['T']:
                K, delta, T, a, b = s['K'], s['delta'], s['T'], s['a'], s['b']
                if np.any((K+delta)%2) or np.any(np.abs(delta)>K):
                    raise AssertionError('Conteos condicionales inconsistentes')
                successes = (K+delta)//2
                p = np.minimum(1., 2*binom.cdf(np.minimum(successes, K-successes), K, .5))
                den = np.sqrt((a*(1-a/T))[self.i]*(b*(1-b/T))[self.j])
                r = np.divide((s['prod']+delta)/2-a[self.i]*b[self.j]/T, den,
                              out=np.zeros_like(den), where=den>0)
                p[den<=0] = 1.
            results.append((p, np.clip(r,-1.,1.)))
        ps = np.stack([x[0] for x in results], axis=1)
        rs = np.stack([x[1] for x in results], axis=1)
        order = sorted(range(len(LAGS)), key=lambda k:(abs(LAGS[k]),LAGS[k]))
        best = np.array(order)[np.argmin(ps[:,order],axis=1)]
        W, L = np.zeros((self.n,self.n)), np.zeros((self.n,self.n))
        W[tri] = rs[np.arange(len(self.i)),best]; W[self.j,self.i] = W[tri]
        L[tri] = LAGS[best]*BIN_S*1000; L[self.j,self.i] = -L[tri]
        return dict(p=np.minimum(1.,len(LAGS)*ps.min(1)),r=W,lags=L)


def residual_por_lotes(strata, batch_size=512, covariance=None):
    """PMF exhaustiva original; convolución FFT por filas (error ~1e-14).

    No hay muestreo Monte Carlo ni selección de pares por tamaño del peso.
    Se valida contra inferir() y contra las máscaras BY originales completas.
    """
    if not strata or any(len(g)<2 for g in strata):
        raise ValueError('Se necesitan dos ensayos por fase')
    n = strata[0][0].shape[1]
    i,j = np.triu_indices(n,1)
    observed, shift = np.zeros(len(i),np.int32), np.zeros(len(i),np.int32)
    all_scores = []
    for _, _, X in bloques(strata):
        m,T,_ = X.shape
        z = X.transpose(2,0,1).reshape(n*m,T).astype(np.float32)
        gram = np.rint((z@z.T).reshape(n,m,n,m)[i,:,j,:]).astype(np.int32)
        observed += np.trace(gram,axis1=1,axis2=2)
        perms = permutaciones(m)
        scores = np.stack([gram[:,np.arange(m),perm].sum(1) for perm in perms],axis=1)
        low = scores.min(1); shift += low
        all_scores.append((scores-low[:,None]).astype(np.int16 if m*T<32767 else np.int32))
    _,r,estimable,_ = covarianza_residual(strata) if covariance is None else covariance
    active = np.flatnonzero(estimable[i]&estimable[j])
    p = np.ones(len(i))
    for offset in range(0,len(active),batch_size):
        ids = active[offset:offset+batch_size]
        row_scores = [scores[ids] for scores in all_scores]
        support = sum(scores.max(1) for scores in row_scores)
        length = next_fast_len(int(support.max())+1)
        spectrum = np.ones((len(ids),length//2+1),complex)
        for scores in row_scores:
            width = int(scores.max())+1
            if width==1:
                continue
            codes = scores+np.arange(len(ids))[:,None]*width
            hist = np.bincount(codes.ravel(),minlength=len(ids)*width).reshape(len(ids),width)/scores.shape[1]
            spectrum *= rfft(hist,n=length,axis=1)
        dist = np.maximum(irfft(spectrum,n=length,axis=1),0.)
        # Quitar redondeos fuera del soporte exacto de cada pareja.
        dist[np.arange(length)[None,:]>support[:,None]] = 0.
        dist /= dist.sum(1)[:,None]
        index = observed[ids]-shift[ids]
        if np.any(index<0) or np.any(index>support):
            raise AssertionError('Score fuera del soporte')
        lower = np.cumsum(dist,axis=1)[np.arange(len(ids)),index]
        upper = np.cumsum(dist[:,::-1],axis=1)[:,::-1][np.arange(len(ids)),index]
        p[ids] = np.minimum(1.,2*np.minimum(lower,upper))
    return dict(p=p,r=r)


class MediaResidualGlobal:
    """Media por bin relativo, fija entre repeticiones de una misma fase.

    La correlación de una ventana reúne ese intervalo en todas las
    repeticiones. La media no se vuelve a estimar con un prefijo cronológico.
    """
    def __init__(self, trials, mean_path=None):
        if not trials:
            raise ValueError('Se necesitan repeticiones para estimar la media')
        self.trials = trials
        self.n = trials[0].shape[1]
        self.length = max(len(X) for X in trials)
        if mean_path is not None:
            try:
                with np.load(mean_path, allow_pickle=False) as saved:
                    self.mean, self.counts = saved['mean'], saved['counts']
                if self.mean.shape == (self.length, self.n) and self.counts.shape == (self.length,) and np.all(self.counts > 0):
                    return
            except (OSError, ValueError, KeyError):
                pass
        sums = np.zeros((self.length, self.n), float)
        self.counts = np.zeros(self.length, int)
        for X in trials:
            if X.ndim != 2 or X.shape[1] != self.n or not len(X):
                raise ValueError('Repeticiones incompatibles')
            sums[:len(X)] += X
            self.counts[:len(X)] += 1
        self.mean = sums / self.counts[:, None]
        if mean_path is not None:
            from pathlib import Path
            dest = Path(mean_path)
            dest.parent.mkdir(parents=True, exist_ok=True)
            temporary = dest.with_suffix('.tmp')
            with temporary.open('wb') as stream:
                np.savez_compressed(stream, mean=self.mean, counts=self.counts)
            temporary.replace(dest)

    def window(self, start, end):
        if not 0 <= start < end <= self.length:
            raise ValueError('Ventana relativa fuera de la fase')
        trials = [X[start:min(end, len(X))] for X in self.trials if len(X) > start]
        if len(trials) < 2:
            raise ValueError('Se necesitan al menos dos repeticiones de esta ventana')
        C = np.zeros((self.n, self.n), float)
        total = 0
        for X in trials:
            Y = X.astype(np.float32)
            C += Y.T @ Y
            total += len(X)
        # Los contribuyentes por bin son los mismos que en la media global.
        weighted_mean = self.mean[start:end] * np.sqrt(self.counts[start:end, None])
        C -= weighted_mean.T @ weighted_mean
        v = np.maximum(np.diag(C), 0.)
        den = np.sqrt(v[:, None] * v[None, :])
        r = np.divide(C, den, out=np.zeros_like(C), where=den > 1e-12)
        np.fill_diagonal(r, np.where(v > 1e-12, 1., 0.))
        covariance = C / total, np.clip(r, -1., 1.), v > 1e-12, total
        return residual_por_lotes([trials], covariance=covariance)

    def repetitions(self, start, end):
        """Pearson de cada ensayo, con p nominal de reasignación de ensayos.

        La media global queda fija. Para una pareja neuronal y un ensayo
        concreto, permutar independientemente los ensayos de ambas neuronas
        produce m² asignaciones equiprobables bajo intercambiabilidad. Se
        comparan |r|, incluyendo el observado y los empates; p nunca es cero.
        Las trazas completas conservan su autocorrelación temporal. No se
        aplica BY ni se agrupan los residuos observados de distintos ensayos.
        """
        if not 0 <= start < end <= self.length or end-start < 2:
            raise ValueError('La ventana debe contener al menos dos bins')
        indices = np.array([k for k, X in enumerate(self.trials) if len(X) >= end], int)
        if len(indices) < 2:
            raise ValueError('Se necesitan dos repeticiones completas de la ventana')
        traces = np.stack([self.trials[k][start:end].astype(float)-self.mean[start:end]
                           for k in indices])
        traces -= traces.mean(axis=1, keepdims=True)
        norms = np.sqrt(np.sum(traces*traces, axis=1))
        valid = norms > 1e-12
        normalized = np.divide(traces, norms[:, None, :], out=np.zeros_like(traces),
                               where=valid[:, None, :])
        i, j = np.triu_indices(self.n, 1)
        observed = np.stack([(Y.T@Y)[i, j] for Y in normalized])
        observed = np.clip(observed, -1., 1.)
        estimable = valid[:, i] & valid[:, j]
        counts = np.zeros_like(observed, dtype=np.int64)
        threshold = np.abs(observed)-1e-12
        # R(b,a) es la transpuesta de R(a,b); contar ambas asignaciones.
        for a in range(len(indices)):
            for b in range(a, len(indices)):
                cross = normalized[a].T@normalized[b]
                counts += np.abs(cross[i, j])[None, :] >= threshold
                if a != b:
                    counts += np.abs(cross[j, i])[None, :] >= threshold
        p = counts/float(len(indices)**2)
        p[~estimable] = 1.
        observed[~estimable] = 0.
        return dict(indices=indices, r=observed, p=p, estimable=estimable,
                    null_combinations=np.array(len(indices)**2, dtype=np.int64))


class FamiliaBY:
    """33 grafos: sustituir el grafo activo por su prefijo o su evento aislado.

    Los demás grafos mantienen sus p globales de referencia. Al completar el
    prefijo se recupera exactamente la familia global. No controla explorar
    repetidamente el eje temporal; esos cortes se presentan como exploratorios.
    """
    def __init__(self, references, alpha=.05):
        self.references = references
        self.size = sum(len(p) for p in references.values())
        self.bound = alpha/np.sum(1/np.arange(1,self.size+1,dtype=float))

    def reference(self, key):
        arrays = [p[p<=self.bound] for k,p in self.references.items() if k!=key]
        return np.sort(np.concatenate(arrays)) if arrays else np.empty(0)

    def mask(self, p, reference):
        candidates = np.sort(np.concatenate((reference,p[p<=self.bound])))
        eligible = candidates<=self.bound*np.arange(1,len(candidates)+1)/self.size
        return p<=candidates[np.flatnonzero(eligible)[-1]] if eligible.any() else np.zeros(len(p),bool)
