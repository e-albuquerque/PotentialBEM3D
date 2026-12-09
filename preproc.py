"""
Pré-processador didático para o solver POTENCIAL3D (MEC 3D - Equação de Laplace).

Funções principais:
  1. Lê a malha superficial quadrática 3D gerada pelo Gmsh ('cube.msh') via meshio.
  2. Converte a ordenação local de nós do Gmsh (quad9) para a convenção
     anti-horária do MEC ([0, 4, 1, 5, 2, 6, 3, 7, 8]).
  3. Gera automaticamente uma linha de pontos internos ao longo do eixo central
     do cubo na direção do gradiente de potencial.
  4. Escreve o arquivo de entrada estacionário ('cube6b.dat') com condições de
     contorno reais escalares (sem frequências e sem velocidade de onda).
  5. Salva a visualização 3D das faces físicas e pontos internos ('cube_faces.png').
"""

import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import meshio
from input_data import input_data


def extract_scalar_bc_value(raw_val):
    """Converte o valor prescrito em input_data.py para float escalar real."""
    if isinstance(raw_val, (list, tuple, np.ndarray)):
        return float(raw_val[0])
    return float(raw_val)


def compute_inodes(file_name, bound_cond):
    """
    Lê o arquivo .msh do Gmsh e extrai nós de contorno, elementos quadráticos
    ('quad9' e/ou 'triangle6') e mapeamento das Physical Surfaces.
    """
    mesh = meshio.read(file_name + '.msh')
    coordinates = mesh.points
    field_data = mesh.field_data

    elem_blocks = []
    seg_blocks = []
    type_blocks = []

    for ctype in ('quad9', 'triangle6'):
        if ctype in mesh.cells_dict and ctype in mesh.cell_data_dict.get('gmsh:physical', {}):
            cells = mesh.cells_dict[ctype]
            segs = mesh.cell_data_dict['gmsh:physical'][ctype]
            elem_blocks.append(cells)
            seg_blocks.append(segs)
            type_blocks.extend([ctype] * len(cells))

    if not elem_blocks:
        raise ValueError(f"Nenhum elemento quadrático ('quad9' ou 'triangle6') encontrado em '{file_name}.msh'.")

    bc_info = {}
    for key, value in bound_cond.items():
        if key not in field_data:
            raise KeyError(f"Physical Surface '{key}' não encontrada na malha '{file_name}.msh'.")
        segment = int(field_data[key][0])
        bc_info[key] = {
            'segment': segment,
            'type': int(value['type']),
            'value': extract_scalar_bc_value(value['value']),
        }

    unique_nodes = np.unique(np.concatenate([blk.ravel() for blk in elem_blocks]))

    return {
        'nodes': unique_nodes,
        'coordinates': coordinates,
        'elem_blocks': elem_blocks,
        'seg_blocks': seg_blocks,
        'cell_types': type_blocks,
        'bc_info': bc_info,
        'field_data': field_data,
    }


def mount_bcs(seg_blocks, bc_info):
    """
    Associa a cada elemento da malha o código de condição de contorno
    (0 = Dirichlet / potencial prescrito, 1 = Neumann / fluxo normal prescrito)
    e o respectivo valor real escalar.
    """
    segments = np.concatenate(seg_blocks)
    num_elements = len(segments)

    type_bcs = np.zeros(num_elements, dtype=np.int64)
    val_bcs = np.zeros(num_elements, dtype=np.float64)

    for i, segment_index in enumerate(segments):
        matched = False
        for bc_data in bc_info.values():
            if bc_data['segment'] == int(segment_index):
                type_bcs[i] = bc_data['type']
                val_bcs[i] = bc_data['value']
                matched = True
                break
        if not matched:
            raise ValueError(f"Elemento {i + 1} possui tag física {segment_index} sem condição de contorno.")

    return type_bcs, val_bcs


def generate_central_internal_points(computed_data, num_points=11):
    """
    Gera uma linha de pontos estritamente internos ao longo do eixo central do
    cubo alinhado com a direção principal de condução/potencial 1D.
    """
    coords = computed_data['coordinates'][computed_data['nodes']]
    mins = coords.min(axis=0)
    maxs = coords.max(axis=0)
    centers = 0.5 * (mins + maxs)

    # Identifica automaticamente o eixo entre a face Dirichlet (u prescrito) e a face oposta ativa
    axis_idx = 1  # Padrão: eixo Y (entre sup5 em y=0 e sup6 em y=6)
    bc_info = computed_data['bc_info']
    dirichlet_tags = [d['segment'] for d in bc_info.values() if d['type'] == 0]
    active_tags = [d['segment'] for d in bc_info.values() if abs(d['value']) > 0.0]

    if dirichlet_tags and active_tags:
        all_cells = []
        all_segs = []
        for cells, segs in zip(computed_data['elem_blocks'], computed_data['seg_blocks']):
            for cell, seg in zip(cells, segs):
                all_cells.append(cell)
                all_segs.append(int(seg))

        dir_nodes = np.unique([n for c, s in zip(all_cells, all_segs) if s == dirichlet_tags[0] for n in c])
        act_nodes = np.unique([n for c, s in zip(all_cells, all_segs) if s == active_tags[0] for n in c])
        dir_pts = computed_data['coordinates'][dir_nodes]
        act_pts = computed_data['coordinates'][act_nodes]

        for d in range(3):
            if np.std(dir_pts[:, d]) < 1.0e-6 and abs(np.mean(act_pts[:, d]) - np.mean(dir_pts[:, d])) > 1.0e-3:
                axis_idx = d
                break

    if num_points <= 0:
        return np.empty((0, 3), dtype=np.float64), axis_idx

    # Respeita a distância mínima recomendada no MEC (d >= h/2, aqui 1.0 m) das
    # faces de extremidade para evitar efeito de camada limite (quase-singularidade)
    span = maxs[axis_idx] - mins[axis_idx]
    margin = span / 6.0
    line_vals = np.linspace(mins[axis_idx] + margin, maxs[axis_idx] - margin, num_points)
    int_points = np.tile(centers, (num_points, 1))
    int_points[:, axis_idx] = line_vals
    return int_points, axis_idx


def format_num(val):
    """Formata coordenadas e valores reais de forma limpa e legível."""
    val_rounded = round(float(val), 6)
    if abs(val_rounded) < 1.0e-12:
        val_rounded = 0.0
    if val_rounded.is_integer():
        return f"{int(val_rounded)}.0"
    return f"{val_rounded:g}"


def create_input_file(filename, computed_data, int_points, type_bcs, val_bcs):
    """
    Escreve o arquivo .dat de entrada para o solver Fortran POTENCIAL3D
    (formulação estacionária de Laplace 3D com variáveis reais).
    """
    coordinates = computed_data['coordinates']
    boundary_nodes = computed_data['nodes']
    num_nodes = len(boundary_nodes)

    # Mapeamento 0-based do Gmsh -> 1-based contíguo do MEC
    old_to_new = {int(old_idx): new_id for new_id, old_idx in enumerate(boundary_nodes, start=1)}

    # Permutação do elemento quad9 do Gmsh [c0, c1, c2, c3, m01, m12, m23, m30, center]
    # para a numeração anti-horária do MEC [c0, m01, c1, m12, c2, m23, c3, m30, center]
    gmsh_to_bem_quad9 = [0, 4, 1, 5, 2, 6, 3, 7, 8]

    ordered_elements = []
    for cells in computed_data['elem_blocks']:
        for cell in cells:
            if len(cell) == 9:
                cell_bem = cell[gmsh_to_bem_quad9]
            elif len(cell) == 6:
                cell_bem = cell
            else:
                raise ValueError(f"Elemento com {len(cell)} nós não suportado (use quad9 ou tri6).")
            ordered_elements.append([old_to_new[int(idx)] for idx in cell_bem])

    num_elements = len(ordered_elements)
    num_internal = len(int_points) if int_points is not None else 0

    with open(filename, 'w', encoding='utf-8') as f:
        # 1. Linha de título
        f.write("CUBIC DOMAIN UNDER STEADY-STATE UNIFORM FLUX (LAPLACE 3D - QUADRATIC ELEMENTS)\n")

        # 2. Linha de parâmetros básicos: N (nós), NE (elementos), L (pontos internos)
        f.write(f" {num_nodes},{num_elements},{num_internal}\n")

        # 3. Coordenadas dos nós de contorno
        for old_idx in boundary_nodes:
            node_id = old_to_new[int(old_idx)]
            x, y, z = coordinates[old_idx]
            f.write(f" {node_id} {format_num(x)} {format_num(y)} {format_num(z)}\n")

        # 4. Conectividades dos elementos quadráticos (quad9 ou tri6)
        for ie, elem_nodes in enumerate(ordered_elements, start=1):
            ncone = len(elem_nodes)
            nodes_str = " ".join(str(nid) for nid in elem_nodes)
            f.write(f" {ie} {ncone} {nodes_str}\n")

        # 5. Condições de contorno reais escalares por elemento
        for ie, elem_nodes in enumerate(ordered_elements, start=1):
            ncone = len(elem_nodes)
            val_str = " ".join(f"{val_bcs[ie - 1]:.4f}" for _ in range(ncone))
            f.write(f" {ie} {type_bcs[ie - 1]} {val_str}\n")

        # 6. Coordenadas dos pontos internos
        if num_internal > 0:
            for pt in int_points:
                f.write(f" {format_num(pt[0])} {format_num(pt[1])} {format_num(pt[2])}\n")


def generate_preprocessing(output_filename='cube6b.dat', int_points=None):
    """
    Executa todo o fluxo de pré-processamento a partir de input_data.py e cube.msh.
    """
    inp_data = input_data()
    computed_data = compute_inodes(inp_data['file_name'], inp_data['bound_cond'])
    type_bcs, val_bcs = mount_bcs(computed_data['seg_blocks'], computed_data['bc_info'])

    if int_points is None:
        n_int = int(inp_data.get('num_internal_points', 11))
        int_points, axis_idx = generate_central_internal_points(computed_data, num_points=n_int)
        axis_label = ('X', 'Y', 'Z')[axis_idx]
        print(f"Gerados {len(int_points)} pontos internos ao longo do eixo central {axis_label}.")

    create_input_file(output_filename, computed_data, int_points, type_bcs, val_bcs)
    print(f"Arquivo de entrada '{output_filename}' gerado com sucesso "
          f"({len(computed_data['nodes'])} nós, {len(type_bcs)} elementos, "
          f"{len(int_points)} pontos internos).")

    return computed_data, int_points


def plot_mesh_physical_entities(msh_filename='cube.msh', int_points=None,
                                save_filename='cube_faces.png', show=False):
    """
    Renderiza em 3D todas as faces físicas da malha Gmsh (.msh) coloridas por
    Physical Entity, destacando também a linha de pontos internos no domínio.
    """
    if not msh_filename.endswith('.msh'):
        msh_filename += '.msh'

    mesh = meshio.read(msh_filename)
    coords = mesh.points
    field_data = mesh.field_data
    tag_to_name = {int(val[0]): name for name, val in field_data.items()}

    fig = plt.figure(figsize=(10.5, 8.0))
    ax = fig.add_subplot(111, projection='3d')

    cmap = plt.get_cmap('tab10')
    handles = []
    cell_types_2d = ['quad9', 'quad8', 'quad', 'triangle6', 'triangle']

    all_physical_tags = set()
    for ctype in cell_types_2d:
        if ctype in mesh.cell_data_dict.get('gmsh:physical', {}):
            all_physical_tags.update(int(t) for t in mesh.cell_data_dict['gmsh:physical'][ctype])

    for tag_counter, tag in enumerate(sorted(all_physical_tags)):
        name = tag_to_name.get(tag, f'Physical Tag {tag}')
        color = cmap(tag_counter % 10)
        total_elements_in_tag = 0
        tag_verts = []

        for ctype in cell_types_2d:
            if ctype not in mesh.cells_dict:
                continue
            if ctype not in mesh.cell_data_dict.get('gmsh:physical', {}):
                continue

            cells = mesh.cells_dict[ctype]
            phys_tags = mesh.cell_data_dict['gmsh:physical'][ctype]
            matching_idx = np.where(phys_tags == tag)[0]
            if len(matching_idx) == 0:
                continue

            matching_cells = cells[matching_idx]
            total_elements_in_tag += len(matching_cells)

            if ctype in ('quad9', 'quad8', 'quad'):
                verts = [coords[cell[:4]] for cell in matching_cells]
            elif ctype in ('triangle6', 'triangle'):
                verts = [coords[cell[:3]] for cell in matching_cells]
            else:
                verts = [coords[cell] for cell in matching_cells]

            tag_verts.extend(verts)

        if tag_verts:
            poly = Poly3DCollection(
                tag_verts,
                facecolors=color,
                edgecolors='black',
                linewidths=0.65,
                alpha=0.72,
            )
            ax.add_collection3d(poly)
            handles.append(
                mpatches.Patch(
                    facecolor=color,
                    edgecolor='black',
                    label=f"{name} ({total_elements_in_tag} elem. quad9)",
                )
            )

    if int_points is not None and len(int_points) > 0:
        ax.scatter(
            int_points[:, 0], int_points[:, 1], int_points[:, 2],
            color='#b30000', s=38, depthshade=False, zorder=10,
        )
        handles.append(
            Line2D(
                [0], [0], marker='o', color='w',
                markerfacecolor='#b30000', markersize=7,
                label=f"Pontos internos ({len(int_points)} pts)",
            )
        )

    ax.set_xlim([coords[:, 0].min(), coords[:, 0].max()])
    ax.set_ylim([coords[:, 1].min(), coords[:, 1].max()])
    ax.set_zlim([coords[:, 2].min(), coords[:, 2].max()])
    ax.set_box_aspect([1, 1, 1])

    ax.set_xlabel('X (m)', fontsize=11, labelpad=8)
    ax.set_ylabel('Y (m)', fontsize=11, labelpad=8)
    ax.set_zlabel('Z (m)', fontsize=11, labelpad=8)
    ax.set_title(
        f'Malha Gmsh 3D ({msh_filename}) - Faces Físicas e Pontos Internos (MEC Laplace 3D)',
        fontsize=12.5, pad=15,
    )

    if handles:
        ax.legend(
            handles=handles,
            loc='upper left',
            bbox_to_anchor=(1.04, 1.0),
            title='Entidades Físicas (Gmsh)',
            fontsize=9.5,
            title_fontsize=10.5,
        )

    plt.tight_layout()
    if save_filename:
        plt.savefig(save_filename, dpi=300, bbox_inches='tight')
        print(f"Visualização 3D da malha salva em '{save_filename}'.")

    if show:
        plt.show()
    else:
        plt.close(fig)

    return fig, ax


if __name__ == '__main__':
    computed_data, int_pts = generate_preprocessing(output_filename='cube6b.dat')
    plot_mesh_physical_entities(
        msh_filename='cube.msh',
        int_points=int_pts,
        save_filename='cube_faces.png',
        show=False,
    )
