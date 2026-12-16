"""Topología de redes ya procesadas, sin dependencias de los registros originales."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, shortest_path
from set2_metricas import clases, INDICES, TYPE_NAMES

METRICS = {
    'eficiencia_global': 'Eficiencia global', 'clustering_medio': 'Clustering medio',
    'transitividad': 'Transitividad', 'componente_mayor': 'Fracción en componente mayor',
    'grado_CV': 'CV del grado',
    **{'asortatividad_'+k: 'Asortatividad · '+k for k in INDICES},
    **{'participacion_'+k: 'Participación · '+k for k in INDICES},
}
def topologia(nodes,edges):
    if edges is None or len(nodes) < 2:
        return {k:None for k in METRICS if k not in ('fano_mediano','CV2_mediano')}
    n=len(nodes);A=np.zeros((n,n),np.int32)
    for edge in edges:
        i,j=edge[:2]
        if i!=j:
            A[i,j]=A[j,i]=1
    sparse=csr_matrix(A);degree=A.sum(1)
    _,labels=connected_components(sparse,directed=False)
    largest=np.max(np.bincount(labels))/n
    if np.any(A):
        D=shortest_path(sparse,directed=False,unweighted=True,method='D')
        inverse=np.divide(1.,D,out=np.zeros_like(D),where=np.isfinite(D)&(D>0))
        efficiency=float(inverse.sum()/(n*(n-1)))
        # diag(A^3) cuenta dos orientaciones de cada triángulo incidente.
        triangles2=np.asarray(sparse.multiply(sparse@sparse).sum(axis=1)).ravel()
    else:
        efficiency=0.;triangles2=np.zeros(n)
    triples=degree*(degree-1)
    cluster=np.divide(triangles2,triples,out=np.zeros(n),where=triples>0)
    out=dict(eficiencia_global=efficiency,clustering_medio=float(cluster.mean()),
        transitividad=float(triangles2.sum()/triples.sum()) if triples.sum() else 0.,
        componente_mayor=float(largest),grado_CV=float(degree.std()/degree.mean()) if degree.mean() else None)
    for index in INDICES:
        cc=clases(nodes,index);valid=cc>=0
        sub=A[np.ix_(valid,valid)];cats=cc[valid]
        if not len(sub):
            out['asortatividad_'+index]=None;out['participacion_'+index]=None;continue
        e=np.zeros((3,3))
        for i in range(3):
            for j in range(3):
                e[i,j]=sub[np.ix_(cats==i,cats==j)].sum()
        if e.sum():
            e/=e.sum();a=e.sum(1);expected=float(a@a)
            assort=(np.trace(e)-expected)/(1-expected) if expected<1-1e-12 else None
        else:
            assort=None
        k=sub.sum(1);mix=np.stack([sub[:,cats==c].sum(1) for c in range(3)],axis=1)
        fractions=np.divide(mix,k[:,None],out=np.zeros_like(mix,dtype=float),where=k[:,None]>0)
        part=np.where(k>0,1-np.sum(fractions**2,axis=1),0.)
        out['asortatividad_'+index]=float(assort) if assort is not None else None
        out['participacion_'+index]=float(np.mean(part))
    return out


LABELS = {**METRICS, 'n_neuronas': 'Número de neuronas', 'n_aristas': 'Número de aristas',
          'grado_medio': 'Grado medio', 'densidad': 'Densidad', 'aisladas': 'Fracción de aisladas'}
POPULATIONS = {'global': dict(nombre='Red global · todas las células', indice='global', categoria='Todas'),
    **{f'{index}:{i}': dict(nombre=f'{index} · {name}', indice=index, categoria=name)
       for index in INDICES for i, name in enumerate(TYPE_NAMES[index])}}


def poblaciones(nodes, edges):
    """Las subredes conservan aisladas y sólo las aristas entre sus células."""
    output = {}
    for population in POPULATIONS:
        if population == 'global':
            ids = np.arange(len(nodes))
        else:
            index, category = population.split(':')
            ids = np.flatnonzero(clases(nodes, index) == int(category))
        remap = {int(old): new for new, old in enumerate(ids)}
        subset = [nodes[i] for i in ids]
        unique = None if edges is None else {tuple(sorted((remap[int(e[0])], remap[int(e[1])])))
            for e in edges if e[0] != e[1] and e[0] in remap and e[1] in remap}
        values = topologia(subset, unique)
        n = len(subset)
        values['n_neuronas'] = n  # ausencia de una categoría es un conteo válido de cero
        values['n_aristas'] = len(unique) if unique is not None else None
        values['grado_medio'] = 2*len(unique)/n if n and unique is not None else None
        values['densidad'] = 2*len(unique)/(n*(n-1)) if n > 1 and unique is not None else None
        degree = np.zeros(n, int)
        for a, b in unique or ():
            degree[a] += 1; degree[b] += 1
        values['aisladas'] = float(np.mean(degree == 0)) if n and unique is not None else None
        output[population] = values
    return output
