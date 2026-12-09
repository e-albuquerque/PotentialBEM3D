"""
Pós-processador didático para o solver POTENCIAL3D (MEC 3D - Equação de Laplace).

Lê os resultados numéricos exportados pelo Fortran em 'pot_flux.dat', calcula a
solução analítica estacionária exata da Equação de Laplace (nabla^2 u = 0) para
o problema de condução/potencial 1D no cubo 3D:

    u(xi) = u0 + q0 * xi,     q(xi = L) = +q0,     q(xi = 0) = -q0

Imprime tabelas comparativas com erros relativos percentuais (nós de contorno,
pontos internos e fluxo normal de reação) e gera o gráfico de alta qualidade
'result_plot.png'.
"""

import os
import numpy as np
import matplotlib.pyplot as plt
import meshio
from input_data import input_data


def extract_scalar_bc_value(raw_val):
    """Converte o valor de condição de contorno em float escalar."""
    if isinstance(raw_val, (list, tuple, np.ndarray)):
        return float(raw_val[0])
    return float(raw_val)


def detect_1d_laplace_setup(inp_params):
    """
    Identifica automaticamente o eixo de condução 1D (X, Y ou Z), a origem xi_0,
    o comprimento L do cubo, o potencial de referência u0 e o gradiente/fluxo q0
    a partir de input_data.py e cube.msh.
    """
    bound_cond = inp_params.get('bound_cond', {})
    msh_path = inp_params.get('file_name', 'cube') + '.msh'

    # Configuração padrão (cubo 6x6x6 m com u(0) = 0 em sup5 e q0 = 50 em sup6)
    length = 6.0
    u0 = 0.0
    q0 = 50.0
    axis_idx = 1
    axis_name = 'Y'
    xi_zero = 0.0
    positive_dir = 1.0

    dirichlet_surfaces = []
    neumann_nonzero_surfaces = []

    for surf_name, bc in bound_cond.items():
        val = extract_scalar_bc_value(bc['value'])
        if int(bc['type']) == 0:
            dirichlet_surfaces.append((surf_name, val))
        elif int(bc['type']) == 1 and abs(val) > 0.0:
            neumann_nonzero_surfaces.append((surf_name, val))

    ref_surface = None
    opp_surface = None
    opp_is_neumann = True

    if len(dirichlet_surfaces) == 1 and len(neumann_nonzero_surfaces) >= 1:
        ref_surface, u0 = dirichlet_surfaces[0]
        opp_surface, q0 = neumann_nonzero_surfaces[0]
        opp_is_neumann = True
    elif len(dirichlet_surfaces) >= 2:
        dirichlet_surfaces.sort(key=lambda item: item[1])
        ref_surface, u0 = dirichlet_surfaces[0]
        opp_surface, u_opp = dirichlet_surfaces[-1]
        opp_is_neumann = False

    if os.path.exists(msh_path) and ref_surface and opp_surface:
        mesh = meshio.read(msh_path)
        coords = mesh.points
        field_data = mesh.field_data

        ctype = 'quad9' if 'quad9' in mesh.cells_dict else 'triangle6'
        cells = mesh.cells_dict[ctype]
        phys_tags = mesh.cell_data_dict['gmsh:physical'][ctype]

        ref_tag = int(field_data[ref_surface][0])
        opp_tag = int(field_data[opp_surface][0])

        ref_pts = coords[np.unique(cells[phys_tags == ref_tag])]
        opp_pts = coords[np.unique(cells[phys_tags == opp_tag])]

        for d, name in enumerate(('X', 'Y', 'Z')):
            c_ref = float(np.mean(ref_pts[:, d]))
            c_opp = float(np.mean(opp_pts[:, d]))
            if np.std(ref_pts[:, d]) < 1.0e-6 and abs(c_opp - c_ref) > 1.0e-3:
                axis_idx = d
                axis_name = name
                xi_zero = c_ref
                length = abs(c_opp - c_ref)
                positive_dir = 1.0 if c_opp > c_ref else -1.0
                if not opp_is_neumann:
                    q0 = (u_opp - u0) / length
                break

    return {
        'length': length,
        'u0': u0,
        'q0': q0,
        'axis_idx': axis_idx,
        'axis_name': axis_name,
        'xi_zero': xi_zero,
        'positive_dir': positive_dir,
        'ref_surface': ref_surface,
        'opp_surface': opp_surface,
    }


def read_pot_flux(filename='pot_flux.dat'):
    """
    Lê a tabela estruturada gerada pelo solver Fortran POTENCIAL3D via numpy.loadtxt.

    Colunas de pot_flux.dat:
        0: POINT_TYPE (0 = contorno, 1 = interno)
        1: ID
        2: BC_CODE    (0 = Dirichlet, 1 = Neumann, 2 = Interno)
        3: X | 4: Y | 5: Z | 6: POTENTIAL | 7: FLUX
    """
    raw = np.loadtxt(filename, comments='#')
    data = np.atleast_2d(raw)
    if data.size == 0 or data.shape[1] < 8:
        raise ValueError(f"Arquivo '{filename}' vazio ou com número inesperado de colunas.")

    return {
        'point_type': data[:, 0].astype(int),
        'point_id': data[:, 1].astype(int),
        'bc_code': data[:, 2].astype(int),
        'coords': data[:, 3:6],
        'u_bem': data[:, 6],
        'q_bem': data[:, 7],
    }


def main():
    pot_flux_file = 'pot_flux.dat'
    output_plot = 'result_plot.png'

    # 1. Leitura dos resultados numéricos do Fortran e configuração analítica
    res = read_pot_flux(pot_flux_file)
    inp_params = input_data()
    setup = detect_1d_laplace_setup(inp_params)

    L = setup['length']
    u0 = setup['u0']
    q0 = setup['q0']
    axis_idx = setup['axis_idx']
    axis_name = setup['axis_name']
    xi_zero = setup['xi_zero']
    pos_dir = setup['positive_dir']

    xi_all = pos_dir * (res['coords'][:, axis_idx] - xi_zero)
    u_exact_all = u0 + q0 * xi_all
    u_scale = max(abs(u0 + q0 * L), abs(u0), 1.0)

    is_bnd = res['point_type'] == 0
    is_int = res['point_type'] == 1
    is_dirichlet_bnd = is_bnd & (res['bc_code'] == 0)
    is_solved_u_bnd = is_bnd & (res['bc_code'] == 1)

    # Erros relativos nos potenciais do contorno
    u_bnd_num = res['u_bem'][is_bnd]
    u_bnd_exa = u_exact_all[is_bnd]
    safe_bnd_den = np.where(np.abs(u_bnd_exa) > 1.0e-12, np.abs(u_bnd_exa), u_scale)
    rel_err_bnd_pt = 100.0 * np.abs(u_bnd_num - u_bnd_exa) / safe_bnd_den

    # Erros relativos nos pontos internos
    u_int_num = res['u_bem'][is_int]
    u_int_exa = u_exact_all[is_int]
    safe_int_den = np.where(np.abs(u_int_exa) > 1.0e-12, np.abs(u_int_exa), u_scale)
    rel_err_int_pt = 100.0 * np.abs(u_int_num - u_int_exa) / safe_int_den

    # Erros relativos no fluxo normal de reação na face Dirichlet (xi = 0 -> q_exato = -q0)
    q_dir_num = res['q_bem'][is_dirichlet_bnd]
    q_dir_exa = -q0
    rel_err_q_dir = 100.0 * np.abs(q_dir_num - q_dir_exa) / max(abs(q_dir_exa), 1.0)

    print("=== Validação Estacionária MEC 3D (Equação de Laplace - POTENCIAL3D) ===")
    print(f"  Domínio cúbico                    : L = {L:.2f} m")
    print(f"  Direção do gradiente 1D           : eixo {axis_name} em [0, {L:.2f}] m")
    print(f"  Potencial prescrito em {axis_name} = 0 m    : u0 = {u0:.4f} (face '{setup['ref_surface']}')")
    print(f"  Fluxo normal prescrito em {axis_name} = {L:g} m : q0 = {q0:.4f} (face '{setup['opp_surface']}')")
    print(f"  Solução analítica exata           : u({axis_name}) = {u0:g} + {q0:g} * {axis_name}")
    print(f"  Pontos avaliados em '{pot_flux_file}': {np.sum(is_bnd)} nós de contorno + "
          f"{np.sum(is_int)} pontos internos\n")

    # Tabela 1: Perfil espacial do potencial (planos de nós de contorno + pontos internos)
    print(f"{'Origem':<16} | {axis_name + ' (m)':>8} | {'u MEC (médio)':>15} | "
          f"{'u Analítico':>13} | {'Erro Abs. Máx.':>14} | {'Erro Rel. Máx. (%)':>18}")
    print("-" * 96)

    # Agrupa nós de contorno por plano de coordenada xi (arredondado em 1e-4 m)
    xi_bnd = xi_all[is_bnd]
    unique_planes = np.unique(np.round(xi_bnd, 4))
    rows_to_print = []

    for plane_val in unique_planes:
        mask_plane = np.abs(xi_bnd - plane_val) < 1.0e-3
        u_mean = float(np.mean(u_bnd_num[mask_plane]))
        u_exa = float(u0 + q0 * plane_val)
        abs_max = float(np.max(np.abs(u_bnd_num[mask_plane] - u_exa)))
        rel_max = float(np.max(rel_err_bnd_pt[mask_plane]))
        n_in_plane = int(np.sum(mask_plane))
        rows_to_print.append((plane_val, f"Contorno ({n_in_plane:2d} nós)", u_mean, u_exa, abs_max, rel_max))

    for pid, xi_p, u_num_p, u_exa_p, r_err_p in zip(
        res['point_id'][is_int], xi_all[is_int], u_int_num, u_int_exa, rel_err_int_pt
    ):
        abs_p = abs(float(u_num_p - u_exa_p))
        rows_to_print.append((float(xi_p), f"Interno #{pid:<2d}", float(u_num_p), float(u_exa_p), abs_p, float(r_err_p)))

    rows_to_print.sort(key=lambda item: (round(item[0], 5), 0 if item[1].startswith('Contorno') else 1))

    for xi_v, label_src, u_m, u_e, a_err, r_err in rows_to_print:
        print(f"{label_src:<16} | {xi_v:8.3f} | {u_m:15.7f} | {u_e:13.7f} | "
              f"{a_err:14.3e} | {r_err:18.8f}")

    # Resumo do fluxo normal de reação resolvido na face Dirichlet e normas globais
    max_err_u_bnd = float(np.max(rel_err_bnd_pt[res['bc_code'][is_bnd] == 1])) if np.any(is_solved_u_bnd) else 0.0
    max_err_u_int = float(np.max(rel_err_int_pt)) if len(rel_err_int_pt) > 0 else 0.0
    max_err_q_dir = float(np.max(rel_err_q_dir)) if len(rel_err_q_dir) > 0 else 0.0
    l2_err_u = 100.0 * np.linalg.norm(res['u_bem'] - u_exact_all) / np.linalg.norm(u_exact_all)

    print("\n=== Resumo de Precisão Global e Fluxo de Reação ===")
    if len(q_dir_num) > 0:
        print(f"  Fluxo normal na face '{setup['ref_surface']}' ({axis_name} = 0 m, {len(q_dir_num)} nós):")
        print(f"    q MEC (média / mín / máx)        = {np.mean(q_dir_num):.7f} / "
              f"{np.min(q_dir_num):.7f} / {np.max(q_dir_num):.7f}")
        print(f"    q Analítico exato                = {q_dir_exa:.7f}")
        print(f"    Erro relativo máximo em q        = {max_err_q_dir:.8f} %")
    print(f"  Erro relativo máximo em u (contorno) = {max_err_u_bnd:.8f} %")
    print(f"  Erro relativo máximo em u (interno)  = {max_err_u_int:.8f} %")
    print(f"  Erro relativo global L2 em u         = {l2_err_u:.8f} %")

    # 2. Geração do gráfico comparativo de alta qualidade (result_plot.png)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.6), gridspec_kw={'width_ratios': [1.35, 1.0]})

    xi_line = np.linspace(0.0, L, 300)
    u_line = u0 + q0 * xi_line

    # Painel (a): Distribuição espacial do potencial u(xi)
    ax1.plot(
        xi_line, u_line,
        color='#d62728', linestyle='-', linewidth=2.2, zorder=2,
        label=f'Solução Analítica Exata ($u = {q0:g}\\,{axis_name}$)',
    )
    ax1.scatter(
        xi_all[is_bnd], u_bnd_num,
        facecolors='white', edgecolors='#1f5aa6', linewidths=1.35,
        s=46, zorder=3,
        label=f'MEC 3D - Nós de Contorno ({np.sum(is_bnd)} nós)',
    )
    if np.any(is_int):
        ax1.scatter(
            xi_all[is_int], u_int_num,
            color='#2ca02c', edgecolors='#0f4d0f', marker='D',
            linewidths=0.9, s=48, zorder=4,
            label=f'MEC 3D - Pontos Internos ({np.sum(is_int)} pts)',
        )

    ax1.set_xlabel(f'Coordenada espacial ${axis_name}$ ao longo do cubo (m)', fontsize=11.5)
    ax1.set_ylabel('Potencial Estacionário $u$', fontsize=11.5)
    ax1.set_title('(a) Distribuição Espacial do Potencial $u$: MEC 3D vs. Analítica', fontsize=12)
    ax1.set_xlim(-0.2, L + 0.2)
    ax1.set_ylim(min(0.0, float(np.min(u_line))) - 0.04 * u_scale, float(np.max(u_line)) * 1.07)
    ax1.grid(True, linestyle='--', alpha=0.45)
    ax1.legend(loc='upper left', fontsize=9.8, frameon=True, framealpha=0.95)

    # Painel (b): Perfil espacial do erro relativo percentual pontual
    err_bnd_norm = np.maximum(rel_err_bnd_pt, 1.0e-14)
    ax2.semilogy(
        xi_all[is_bnd], err_bnd_norm,
        linestyle='None', marker='o', markersize=5.5,
        markerfacecolor='white', markeredgecolor='#1f5aa6', markeredgewidth=1.2,
        label='Erro Relativo - Nós de Contorno',
    )
    if np.any(is_int):
        err_int_norm = np.maximum(rel_err_int_pt, 1.0e-14)
        ax2.semilogy(
            xi_all[is_int], err_int_norm,
            linestyle='None', marker='D', markersize=5.8,
            markerfacecolor='#2ca02c', markeredgecolor='#0f4d0f', markeredgewidth=0.9,
            label='Erro Relativo - Pontos Internos',
        )

    ax2.axhline(1.0e-2, color='#d62728', linestyle=':', linewidth=1.3, label='Meta de validação ($0.01\\%$)')
    ax2.set_xlabel(f'Coordenada espacial ${axis_name}$ ao longo do cubo (m)', fontsize=11.5)
    ax2.set_ylabel('Erro Relativo Percentual (%)', fontsize=11.5)
    ax2.set_title('(b) Erro Relativo Pontual $|u_{\\mathrm{MEC}} - u_{\\mathrm{exato}}| / |u_{\\mathrm{exato}}|$', fontsize=12)
    ax2.set_xlim(-0.2, L + 0.2)
    ax2.set_ylim(1.0e-15, 1.0e-1)
    ax2.grid(True, which='both', linestyle='--', alpha=0.4)
    ax2.legend(loc='upper right', fontsize=9.2, frameon=True, framealpha=0.95)

    summary_txt = (
        f"Resumo de Erros Máximos:\n"
        f"• $u$ contorno: {max_err_u_bnd:.2e} %\n"
        f"• $u$ interno : {max_err_u_int:.2e} %\n"
        f"• $q$ reação  : {max_err_q_dir:.2e} %\n"
        f"• Norma $L_2$ : {l2_err_u:.2e} %"
    )
    ax2.text(
        0.04, 0.05, summary_txt,
        transform=ax2.transAxes, fontsize=9.3, va='bottom', ha='left',
        bbox=dict(boxstyle='round,pad=0.45', facecolor='#f8f9fa', edgecolor='#adb5bd', alpha=0.94),
    )

    fig.suptitle(
        f'Validação MEC 3D (Equação de Laplace $\\nabla^2 u = 0$) — Cubo ${L:g}\\,\\mathrm{{m}} \\times {L:g}\\,\\mathrm{{m}} \\times {L:g}\\,\\mathrm{{m}}$ '
        f'($u_0 = {u0:g}$, $q_0 = {q0:g}$, 54 elementos quad9)',
        fontsize=12.8, y=1.02,
    )

    plt.tight_layout()
    plt.savefig(output_plot, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f"\nGráfico comparativo salvo com sucesso em '{output_plot}'.")


if __name__ == '__main__':
    main()
