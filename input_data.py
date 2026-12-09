"""
Parâmetros físicos e condições de contorno para simulação estacionária de
potencial 3D (Equação de Laplace, nabla^2 u = 0) pelo Método dos Elementos
de Contorno (POTENCIAL3D).

Problema benchmark de condução / potencial estacionário 1D em um cubo 3D
de dimensões 6 m x 6 m x 6 m:
  - Face 'sup5' (y = 0 m): Potencial prescrito u = 0.0 (Dirichlet, type = 0)
  - Face 'sup6' (y = 6 m): Fluxo normal uniforme q0 = 50.0 (Neumann, type = 1)
  - Faces laterais 'sup1' (z = 6 m), 'sup3' (z = 0 m),
                   'sup2' (x = 0 m), 'sup4' (x = 6 m):
    Faces isoladas com fluxo normal nulo q = 0.0 (Neumann, type = 1)

Solução analítica exata no domínio [0, 6]^3:
    u(x, y, z) = q0 * y = 50.0 * y
    q(y = 6 m) = +50.0,   q(y = 0 m) = -50.0,   q(faces laterais) = 0.0
"""


def input_data():
    """
    Retorna o dicionário de configuração do modelo estacionário de Laplace 3D.

    Convenção das condições de contorno (bound_cond):
        'type' : 0 -> Potencial escalar u prescrito (Dirichlet)
                 1 -> Fluxo normal externo q = du/dn prescrito (Neumann)
        'value': Valor real escalar prescrito na superfície física
    """
    bound_cond = {
        'sup1': {'type': 1, 'value': 0.0},   # z = 6 m (face isolada: q = 0)
        'sup3': {'type': 1, 'value': 0.0},   # z = 0 m (face isolada: q = 0)
        'sup2': {'type': 1, 'value': 0.0},   # x = 0 m (face isolada: q = 0)
        'sup4': {'type': 1, 'value': 0.0},   # x = 6 m (face isolada: q = 0)
        'sup5': {'type': 0, 'value': 0.0},   # y = 0 m (potencial nulo: u = 0)
        'sup6': {'type': 1, 'value': 50.0},  # y = 6 m (fluxo prescrito: q0 = 50)
    }

    return {
        'file_name': 'cube',
        'bound_cond': bound_cond,
        'num_internal_points': 9,
    }
