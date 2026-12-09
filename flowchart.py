"""
Script didático para geração do fluxograma de execução do solver POTENCIAL3D
(MEC 3D estacionário para a Equação de Laplace) utilizando Graphviz.

Fluxo linear estacionário (sem laço de frequência):
    BEGIN -> INPUT -> GHMAT -> SOLVER -> INTER -> OUTPUT -> END
"""

import os
import shutil
import graphviz

# Garante que o executável 'dot' do MSYS2 UCRT64 seja encontrado no Windows
if shutil.which('dot') is None and os.path.exists(r'C:\msys64\ucrt64\bin\dot.exe'):
    os.environ['PATH'] = r'C:\msys64\ucrt64\bin' + os.pathsep + os.environ.get('PATH', '')

dot = graphviz.Digraph(comment='Flowchart POTENCIAL3D - 3D Laplace BEM', format='png')
dot.attr(rankdir='LR', compound='true', dpi='300')

# Estilos visuais dos blocos
node_attr = {
    'shape': 'box',
    'style': 'filled,rounded',
    'fillcolor': '#d4edda',
    'color': '#8fd19e',
    'fontname': 'sans-serif',
    'fontsize': '11',
}
oval_attr = {
    'shape': 'ellipse',
    'style': 'filled',
    'fillcolor': '#e8e8ff',
    'color': '#b8bce0',
    'fontname': 'sans-serif',
    'fontsize': '11',
}
file_attr = {
    'shape': 'parallelogram',
    'style': 'filled',
    'fillcolor': '#fff3cd',
    'color': '#f0d58c',
    'fontname': 'sans-serif',
    'fontsize': '10',
}

# Nós externos de início e fim
dot.node('BEGIN', 'BEGIN', **oval_attr)
dot.node('END', 'END', **oval_attr)

# Subgrafo representando o programa principal estacionário (sem loop de frequência)
with dot.subgraph(name='cluster_main') as c:
    c.attr(
        label='POTENCIAL3D (MAIN PROGRAM - LAPLACE 3D)',
        fontname='sans-serif',
        fontsize='11',
        style='dashed,rounded',
        color='gray45',
        bgcolor='#fafafa',
    )

    c.node('INFILE', 'INPUT FILE\n(cube6b.dat)', **file_attr)
    c.node('INPUT', 'INPUT\n(Mesh & BCs)', **node_attr)
    c.node('GHMAT', 'GHMAT\n([H] & [G] OpenMP)', **node_attr)
    c.node('SOLVER', 'SOLVER\n(LAPACK DGESV)', **node_attr)
    c.node('INTER', 'INTER\n(Internal Points)', **node_attr)
    c.node('OUTPUT', 'OUTPUT\n(Write Results)', **node_attr)
    c.node('OUTFILE', 'OUTPUT FILES\n(cube6b.out / pot_flux.dat)', **file_attr)

    c.edge('INFILE', 'INPUT')
    c.edge('INPUT', 'GHMAT')
    c.edge('GHMAT', 'SOLVER')
    c.edge('SOLVER', 'INTER')
    c.edge('INTER', 'OUTPUT')
    c.edge('OUTPUT', 'OUTFILE')

# Conexões diretas de entrada e saída do programa principal
dot.edge('BEGIN', 'INPUT')
dot.edge('OUTPUT', 'END')

# Legenda
with dot.subgraph(name='cluster_legend') as leg:
    leg.attr(
        label='Legend',
        fontname='sans-serif',
        fontsize='10',
        color='gray55',
        style='solid',
        bgcolor='#ffffff',
    )
    leg.node('leg_se', 'Start / End', **oval_attr)
    leg.node('leg_sub', 'Module / Stage', **node_attr)
    leg.node('leg_file', 'Data / File', **file_attr)
    leg.edge('leg_se', 'leg_sub', style='invis')
    leg.edge('leg_sub', 'leg_file', style='invis')

dot.render('diagrama_graphviz', format='png', cleanup=True)
print("O fluxograma foi exportado com sucesso como 'diagrama_graphviz.png'!")
