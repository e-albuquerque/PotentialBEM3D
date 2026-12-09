SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 6, 6, 6};

// Superfícies físicas do cubo 6 m x 6 m x 6 m:
//   sup1 (tag 13): face superior z = 6 m
//   sup2 (tag 14): face lateral  x = 0 m
//   sup3 (tag 15): face inferior z = 0 m
//   sup4 (tag 16): face lateral  x = 6 m
//   sup5 (tag 18): face frontal  y = 0 m (potencial prescrito u = 0)
//   sup6 (tag 17): face traseira y = 6 m (fluxo normal uniforme q0 = 50)
Physical Surface("sup1", 13) = {6};
Physical Surface("sup2", 14) = {1};
Physical Surface("sup3", 15) = {5};
Physical Surface("sup4", 16) = {2};
Physical Surface("sup6", 17) = {4};
Physical Surface("sup5", 18) = {3};

// --- MALHA ESTRUTURADA TRANSFINITA COM ELEMENTOS QUADRÁTICOS (quad9) ---
// Definir 4 pontos transfinitos por aresta gera 3 divisões por lado (3 x 3 = 9
// elementos quadráticos Lagrangeanos de 9 nós por face, totalizando 54
// elementos quad9 e 218 nós no contorno do cubo).
// Dica didática: altere "= 4" para "= 2" caso deseje apenas 1 elemento quad9
// por face (6 elementos e 26 nós no total).
Transfinite Curve {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12} = 4;

// Força o mapeamento estruturado nas 6 faces do cubo
Transfinite Surface {1, 2, 3, 4, 5, 6};

Mesh.RecombineAll = 1;       // Recombina triângulos em quadriláteros
Mesh.Algorithm = 8;          // Algoritmo Frontal-Delaunay para quadriláteros
Mesh.ElementOrder = 2;       // Elementos isoparamétricos de 2ª ordem (quadráticos)
Mesh.SecondOrderLinear = 0;  // Gera elementos Lagrangeanos completos de 9 nós (quad9)
