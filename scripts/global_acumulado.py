"""Un solo resultado BY para el global residual y el último prefijo.

El ajuste conjunto pares × prefijos se conserva íntegro. El global presenta
su hipótesis terminal, sin ejecutar otro BY con una familia más pequeña.
BH global, cuando se solicita, sigue siendo una sensibilidad independiente.
"""
from copy import deepcopy

POLICY = 'shared_final_prefix_joint_BY_v1'
GLOBAL_METHOD = 'residual_BY'
CUMULATIVE_METHOD = 'residual_acumulado_BY'


def compartir_resultado_final(graph):
    final = graph['temporal_cumulative_frames'][-1]
    selection = final['selection']
    if selection['correction'] != 'BY' or selection['family'] != 'all_pairs_all_prefixes':
        raise ValueError('El resultado compartido exige BY conjunto entre pares y prefijos')
    graph.setdefault('selections', {})[GLOBAL_METHOD] = deepcopy(selection)
    graph['selection'] = deepcopy(selection)
    graph['reference'] = deepcopy(final['reference'])
    graph['global_result'] = dict(policy=POLICY, estimate_id=final['estimate_id'],
        cumulative_method=CUMULATIVE_METHOD, global_method=GLOBAL_METHOD,
        same_activity=True, same_reference=True, same_test=True, same_p=True, same_q=True)
    if CUMULATIVE_METHOD in final['edges']:
        graph['static'][GLOBAL_METHOD] = deepcopy(final['edges'][CUMULATIVE_METHOD])
        graph.setdefault('reasons', {}).pop(GLOBAL_METHOD, None)
    else:
        graph['static'].pop(GLOBAL_METHOD, None)
        graph.setdefault('reasons', {})[GLOBAL_METHOD] = final['reasons'][CUMULATIVE_METHOD]
    return graph


def configurar(payload):
    payload['version'] = 16
    payload['config'].update(global_result_policy=POLICY, temporal_final_matches_global=True,
        global_residual_correction='BY conjunto entre todos los pares y prefijos; hipótesis terminal compartida',
        chirp_condition_default_method=GLOBAL_METHOD)
    return payload
