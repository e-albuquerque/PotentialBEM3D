! ==============================================================================
! PROGRAMA: POTENCIAL3D (Fortran Moderno 2008 + OpenMP + LAPACK)
!
! PROPOSITO DIDATICO:
!   Solucao de problemas estacionarios tridimensionais de potencial
!   (Equacao de Laplace 3D, nabla^2 u = 0: conducao de calor em regime
!   permanente, eletrostatica, escoamento potencial em meios porosos) pelo
!   Metodo dos Elementos de Contorno (MEC / BEM), utilizando elementos
!   isoparametricos quadraticos de superficie:
!     - Quadrilateros Lagrangeanos biquadraticos de 9 nos (quad9)
!     - Triangulos quadraticos de 6 nos (tri6)
!
! REFERENCIAS TEORICAS:
!   - Dominguez, J. (1993). "Boundary Elements in Dynamics", Computational
!     Mechanics Publications / Elsevier, Cap. 2 e Secao 3.2.
!   - Brebbia, C. A.; Dominguez, J. (1992). "Boundary Elements: An
!     Introductory Course", 2nd ed., Computational Mechanics Publications.
!
! RECURSOS DE FORTRAN MODERNO (Fortran 2008 + OpenMP + LAPACK):
!   1. Arquitetura modular sem COMMON blocks e sem GO TO, com 'implicit none'
!      em todos os escopos.
!   2. Aritmetica real de precisao dupla padronizada (real64 via iso_fortran_env).
!   3. Alocacao 100% dinamica (allocatable) dimensionada em tempo de execucao
!      e liberacao explicita de memoria ao final.
!   4. Separacao clara e didatica entre:
!        (a) Pre-calculo paralelo (OpenMP) da geometria nos pontos de Gauss;
!        (b) Montagem paralela (OpenMP) das matrizes de influencia [H] e [G],
!            com termos diagonais H_ii obtidos pela condicao de potencial
!            constante e regularizacao singular polar de Lachat-Watson;
!        (c) Aplicacao das condicoes de contorno ([H]{u} = [G]{q} => [A]{x} = {b});
!        (d) Resolucao do sistema linear denso real via LAPACK (DGESV);
!        (e) Calculo paralelo (OpenMP) do potencial em pontos internos e
!            exportacao estruturada (.out e pot_flux.dat).
! ==============================================================================

module bem_constants
    use, intrinsic :: iso_fortran_env, only: dp => real64
    implicit none
    public

    ! Constantes matematicas fundamentais em precisao dupla (64 bits)
    real(dp), parameter :: PI      = 4.0_dp * atan(1.0_dp)
    real(dp), parameter :: FOUR_PI = 4.0_dp * PI

    ! Numero maximo de nos por elemento quadratico (9 para quad9, 6 para tri6)
    integer, parameter :: MAX_ELEM_NODES = 9
    ! Numero maximo de pontos de Gauss por elemento (6x6 = 36 para quad9)
    integer, parameter :: MAX_GAUSS_PTS  = 36

    ! --------------------------------------------------------------------------
    ! Quadratura de Gauss-Legendre 1D com 6 pontos no intervalo [-1, 1].
    ! Utilizada na integracao regular de elementos quad9 (6x6 = 36 pontos) e
    ! na integracao singular em subtriangulos colapsados (Lachat-Watson).
    ! --------------------------------------------------------------------------
    real(dp), parameter :: GAUSS_QUAD_PTS(6) = [ &
         0.238619186083197_dp, -0.238619186083197_dp, &
         0.661209386466265_dp, -0.661209386466265_dp, &
         0.932469514203152_dp, -0.932469514203152_dp  ]

    real(dp), parameter :: GAUSS_QUAD_WTS(6) = [ &
         0.467913934572691_dp,  0.467913934572691_dp, &
         0.360761573048139_dp,  0.360761573048139_dp, &
         0.171324492379170_dp,  0.171324492379170_dp  ]

    ! --------------------------------------------------------------------------
    ! Pontos e pesos de Gauss para elementos triangulares regulares (4x4 = 16)
    ! --------------------------------------------------------------------------
    real(dp), parameter :: GAUSS_TRI_RR(4) = [ &
        0.0694318422_dp, 0.3300094782_dp, 0.6699905218_dp, 0.9305681558_dp ]
    real(dp), parameter :: GAUSS_TRI_SS(4) = [ &
        0.0571041961_dp, 0.2768430136_dp, 0.5835904324_dp, 0.8602401357_dp ]
    real(dp), parameter :: GAUSS_TRI_WTS_I(4) = [ &
        0.1739274226_dp, 0.3260725774_dp, 0.3260725774_dp, 0.1739274226_dp ]
    real(dp), parameter :: GAUSS_TRI_WTS_J(4) = [ &
        0.1355069134_dp, 0.2034645680_dp, 0.1298475476_dp, 0.0311809709_dp ]

end module bem_constants


! ==============================================================================
! MODULO: bem_types
!   Define tipos derivados que encapsulam toda a malha, condicoes de contorno
!   estacionarias (reais) e dados geometricos pre-calculados nos pontos de Gauss.
! ==============================================================================
module bem_types
    use bem_constants, only: dp, MAX_ELEM_NODES, MAX_GAUSS_PTS
    implicit none
    public

    ! Modelo completo do problema estacionario de Laplace 3D por MEC
    type :: bem_model_t
        character(len=120) :: title      = ""
        integer            :: n_nodes    = 0   ! Numero de nos de contorno (N)
        integer            :: n_elem     = 0   ! Numero de elementos de contorno (NE)
        integer            :: n_internal = 0   ! Numero de pontos internos (L)

        ! Coordenadas cartesianas (x, y, z) dos nos de contorno: shape (3, n_nodes)
        real(dp), allocatable :: node_coords(:,:)

        ! Conectividade da malha de contorno:
        ! elem_num_nodes(ie) = 6 (tri6) ou 9 (quad9)
        ! elem_conn(k, ie)   = indice global (1..n_nodes) do k-esimo no local
        integer, allocatable :: elem_num_nodes(:)
        integer, allocatable :: elem_conn(:,:)

        ! Condicoes de contorno estacionarias prescritas por elemento:
        ! bc_type(ie) = 0 -> Condicao de Dirichlet (potencial u prescrito)
        ! bc_type(ie) = 1 -> Condicao de Neumann   (fluxo normal q = du/dn prescrito)
        ! bc_val(k, ie)   -> Valor real escalar prescrito no no local k do elemento ie
        integer,  allocatable :: bc_type(:)
        real(dp), allocatable :: bc_val(:,:)

        ! Coordenadas cartesianas dos pontos internos no dominio: shape (3, n_internal)
        real(dp), allocatable :: internal_coords(:,:)

        ! Tabela dinamica de adjacencia no -> elementos (sem limite estatico arbitrario):
        ! node_elem_count(in)  = numero de elementos que compartilham o no global 'in'
        ! node_elements(j, in) = indice do j-esimo elemento conectado ao no 'in'
        integer, allocatable :: node_elem_count(:)
        integer, allocatable :: node_elements(:,:)
    end type bem_model_t

    ! Estrutura com grandezas geometricas pre-calculadas nos pontos de Gauss de
    ! cada elemento regular (evita recalcular funcoes de forma, normais e
    ! Jacobianos para cada no de colocacao).
    type :: elem_gauss_data_t
        integer  :: n_gp = 0
        real(dp) :: xg(3, MAX_GAUSS_PTS)                    = 0.0_dp
        real(dp) :: normal(3, MAX_GAUSS_PTS)                = 0.0_dp
        real(dp) :: weight_jac(MAX_GAUSS_PTS)               = 0.0_dp
        real(dp) :: shape_fn(MAX_ELEM_NODES, MAX_GAUSS_PTS) = 0.0_dp
    end type elem_gauss_data_t

contains

    ! Libera de forma limpa toda a memoria alocada dinamicamente na estrutura
    subroutine free_bem_model(model)
        type(bem_model_t), intent(inout) :: model

        if (allocated(model%node_coords))     deallocate(model%node_coords)
        if (allocated(model%elem_num_nodes))  deallocate(model%elem_num_nodes)
        if (allocated(model%elem_conn))       deallocate(model%elem_conn)
        if (allocated(model%bc_type))         deallocate(model%bc_type)
        if (allocated(model%bc_val))          deallocate(model%bc_val)
        if (allocated(model%internal_coords)) deallocate(model%internal_coords)
        if (allocated(model%node_elem_count)) deallocate(model%node_elem_count)
        if (allocated(model%node_elements))   deallocate(model%node_elements)
    end subroutine free_bem_model

end module bem_types


! ==============================================================================
! MODULO: bem_geometry
!   Interpolacao isoparametrica quadratica (quad9 e tri6), vetores tangentes,
!   vetor normal unitario externo, Jacobiano superficial e pre-calculo paralelo
!   com OpenMP dos pontos de quadratura de Gauss.
! ==============================================================================
module bem_geometry
    use bem_constants, only: dp, MAX_ELEM_NODES, &
                             GAUSS_QUAD_PTS, GAUSS_QUAD_WTS, &
                             GAUSS_TRI_RR, GAUSS_TRI_SS, &
                             GAUSS_TRI_WTS_I, GAUSS_TRI_WTS_J
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Avalia as funcoes de forma N_k(xi1, xi2) e suas derivadas parciais em
    ! relacao as coordenadas intrinsecas (xi1, xi2) para:
    !   - ncone = 9: Quadrilatero Lagrangeano biquadratico em [-1, 1]^2
    !   - ncone = 6: Triangulo quadratico em coordenadas de area (xi1, xi2, xi3)
    !
    ! Numeracao local dos nos (convencao anti-horaria de Dominguez):
    !   quad9: 1,3,5,7 nos vertices; 2,4,6,8 nos meios das arestas; 9 no centro.
    !   tri6 : 1,2,3 nos vertices; 4,5,6 nos meios das arestas.
    ! --------------------------------------------------------------------------
    pure subroutine eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: xi1, xi2
        real(dp), intent(out) :: N_val(MAX_ELEM_NODES)
        real(dp), intent(out) :: dN_dxi1(MAX_ELEM_NODES)
        real(dp), intent(out) :: dN_dxi2(MAX_ELEM_NODES)

        real(dp) :: xi3

        N_val   = 0.0_dp
        dN_dxi1 = 0.0_dp
        dN_dxi2 = 0.0_dp

        if (ncone == 9) then
            ! Funcoes de forma Lagrangeanas biquadraticas (quad9)
            N_val(1) = 0.25_dp * xi1 * xi2 * (xi1 - 1.0_dp) * (xi2 - 1.0_dp)
            N_val(2) = 0.50_dp * (1.0_dp - xi1**2) * xi2 * (xi2 - 1.0_dp)
            N_val(3) = 0.25_dp * xi1 * xi2 * (xi1 + 1.0_dp) * (xi2 - 1.0_dp)
            N_val(4) = 0.50_dp * xi1 * (xi1 + 1.0_dp) * (1.0_dp - xi2**2)
            N_val(5) = 0.25_dp * xi1 * xi2 * (xi1 + 1.0_dp) * (xi2 + 1.0_dp)
            N_val(6) = 0.50_dp * (1.0_dp - xi1**2) * xi2 * (xi2 + 1.0_dp)
            N_val(7) = 0.25_dp * xi1 * xi2 * (xi1 - 1.0_dp) * (xi2 + 1.0_dp)
            N_val(8) = 0.50_dp * xi1 * (xi1 - 1.0_dp) * (1.0_dp - xi2**2)
            N_val(9) = (1.0_dp - xi1**2) * (1.0_dp - xi2**2)

            ! Derivadas parciais dN_k / d(xi1)
            dN_dxi1(1) =  0.25_dp * xi2 * (xi2 - 1.0_dp) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(2) = -xi1 * xi2 * (xi2 - 1.0_dp)
            dN_dxi1(3) =  0.25_dp * xi2 * (xi2 - 1.0_dp) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(4) =  0.50_dp * (1.0_dp - xi2**2) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(5) =  0.25_dp * xi2 * (xi2 + 1.0_dp) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(6) = -xi1 * xi2 * (xi2 + 1.0_dp)
            dN_dxi1(7) =  0.25_dp * xi2 * (xi2 + 1.0_dp) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(8) =  0.50_dp * (1.0_dp - xi2**2) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(9) = -2.0_dp * xi1 * (1.0_dp - xi2**2)

            ! Derivadas parciais dN_k / d(xi2)
            dN_dxi2(1) =  0.25_dp * xi1 * (xi1 - 1.0_dp) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(2) =  0.50_dp * (1.0_dp - xi1**2) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(3) =  0.25_dp * xi1 * (xi1 + 1.0_dp) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(4) = -xi1 * xi2 * (xi1 + 1.0_dp)
            dN_dxi2(5) =  0.25_dp * xi1 * (xi1 + 1.0_dp) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(6) =  0.50_dp * (1.0_dp - xi1**2) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(7) =  0.25_dp * xi1 * (xi1 - 1.0_dp) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(8) = -xi1 * xi2 * (xi1 - 1.0_dp)
            dN_dxi2(9) = -2.0_dp * xi2 * (1.0_dp - xi1**2)
        else
            ! Funcoes de forma do triangulo quadratico de 6 nos (xi3 = 1 - xi1 - xi2)
            xi3 = 1.0_dp - xi1 - xi2
            N_val(1) = xi1 * (2.0_dp * xi1 - 1.0_dp)
            N_val(2) = xi2 * (2.0_dp * xi2 - 1.0_dp)
            N_val(3) = xi3 * (2.0_dp * xi3 - 1.0_dp)
            N_val(4) = 4.0_dp * xi1 * xi2
            N_val(5) = 4.0_dp * xi2 * xi3
            N_val(6) = 4.0_dp * xi3 * xi1

            ! Derivadas parciais dN_k / d(xi1) (usando d(xi3)/d(xi1) = -1)
            dN_dxi1(1) =  4.0_dp * xi1 - 1.0_dp
            dN_dxi1(2) =  0.0_dp
            dN_dxi1(3) =  1.0_dp - 4.0_dp * xi3
            dN_dxi1(4) =  4.0_dp * xi2
            dN_dxi1(5) = -4.0_dp * xi2
            dN_dxi1(6) =  4.0_dp * (xi3 - xi1)

            ! Derivadas parciais dN_k / d(xi2) (usando d(xi3)/d(xi2) = -1)
            dN_dxi2(1) =  0.0_dp
            dN_dxi2(2) =  4.0_dp * xi2 - 1.0_dp
            dN_dxi2(3) =  1.0_dp - 4.0_dp * xi3
            dN_dxi2(4) =  4.0_dp * xi1
            dN_dxi2(5) =  4.0_dp * (xi3 - xi2)
            dN_dxi2(6) = -4.0_dp * xi1
        end if
    end subroutine eval_shape_functions


    ! --------------------------------------------------------------------------
    ! Calcula o ponto cartesiano x(xi1, xi2), o Jacobiano superficial J e o
    ! vetor normal unitario externo n = (t1 x t2) / ||t1 x t2||:
    !   dGamma = ||dx/d(xi1) x dx/d(xi2)|| d(xi1) d(xi2) = J d(xi1) d(xi2)
    ! --------------------------------------------------------------------------
    pure subroutine surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                             x_gp, normal, jacobian)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp), intent(in)  :: N_val(MAX_ELEM_NODES)
        real(dp), intent(in)  :: dN_dxi1(MAX_ELEM_NODES)
        real(dp), intent(in)  :: dN_dxi2(MAX_ELEM_NODES)
        real(dp), intent(out) :: x_gp(3)
        real(dp), intent(out) :: normal(3)
        real(dp), intent(out) :: jacobian

        real(dp) :: t1(3), t2(3), cross_vec(3)
        integer  :: d

        ! Interpolacao isoparametrica das coordenadas e vetores tangentes t1 e t2
        do d = 1, 3
            x_gp(d) = sum(N_val(1:ncone)   * elem_xyz(d, 1:ncone))
            t1(d)   = sum(dN_dxi1(1:ncone) * elem_xyz(d, 1:ncone))
            t2(d)   = sum(dN_dxi2(1:ncone) * elem_xyz(d, 1:ncone))
        end do

        ! Produto vetorial t1 x t2 define a direcao normal externa (regra da mao direita)
        cross_vec(1) = t1(2) * t2(3) - t1(3) * t2(2)
        cross_vec(2) = t1(3) * t2(1) - t1(1) * t2(3)
        cross_vec(3) = t1(1) * t2(2) - t1(2) * t2(1)

        jacobian = norm2(cross_vec)
        normal   = cross_vec / jacobian
    end subroutine surface_point_and_normal


    ! --------------------------------------------------------------------------
    ! Pre-calcula em paralelo (OpenMP) as coordenadas cartesianas, funcoes de
    ! forma, normais unitarias e pesos*Jacobiano nos pontos de Gauss de todos
    ! os elementos da malha.
    ! --------------------------------------------------------------------------
    subroutine precompute_elements_gauss(model, elem_gauss)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(out) :: elem_gauss(:)

        integer  :: ie, m, global_node, ncone, npg, i, j, gp
        real(dp) :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp) :: xi1, xi2, jacobian, w_ij
        real(dp) :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)

        !$omp parallel do default(none) &
        !$omp shared(model, elem_gauss) &
        !$omp private(ie, m, global_node, ncone, npg, i, j, gp, elem_xyz, &
        !$omp         xi1, xi2, jacobian, w_ij, N_val, dN_dxi1, dN_dxi2) &
        !$omp schedule(static)
        do ie = 1, model%n_elem
            ncone    = model%elem_num_nodes(ie)
            elem_xyz = 0.0_dp

            do m = 1, ncone
                global_node    = model%elem_conn(m, ie)
                elem_xyz(:, m) = model%node_coords(:, global_node)
            end do

            if (ncone == 9) then
                npg = 6
            else
                npg = 4
            end if
            elem_gauss(ie)%n_gp = npg * npg

            do i = 1, npg
                do j = 1, npg
                    gp = npg * (i - 1) + j

                    if (ncone == 9) then
                        xi1  = GAUSS_QUAD_PTS(i)
                        xi2  = GAUSS_QUAD_PTS(j)
                        w_ij = GAUSS_QUAD_WTS(i) * GAUSS_QUAD_WTS(j)
                    else
                        xi1  = GAUSS_TRI_SS(j)
                        xi2  = GAUSS_TRI_RR(i) * (1.0_dp - GAUSS_TRI_SS(j))
                        w_ij = GAUSS_TRI_WTS_I(i) * GAUSS_TRI_WTS_J(j)
                    end if

                    call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                    call surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                                  elem_gauss(ie)%xg(:, gp), &
                                                  elem_gauss(ie)%normal(:, gp), &
                                                  jacobian)

                    elem_gauss(ie)%shape_fn(:, gp) = N_val
                    elem_gauss(ie)%weight_jac(gp)  = jacobian * w_ij
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine precompute_elements_gauss

end module bem_geometry


! ==============================================================================
! MODULO: bem_kernels
!   Solucao fundamental estacionaria 3D da Equacao de Laplace (nabla^2 u = 0) e
!   rotinas de integracao numerica sobre elementos regulares e singulares:
!     - Integracao regular por quadratura de Gauss (6x6 quad9 / 4x4 tri6);
!     - Integracao singular por subdivisao em subtriangulos e transformacao
!       polar / quadrilatero colapsado de Lachat-Watson (cancelando
!       analiticamente a singularidade fraca 1/r de u*).
! ==============================================================================
module bem_kernels
    use bem_constants, only: dp, FOUR_PI, MAX_ELEM_NODES, &
                             GAUSS_QUAD_PTS, GAUSS_QUAD_WTS
    use bem_types,     only: elem_gauss_data_t
    use bem_geometry,  only: eval_shape_functions, surface_point_and_normal
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Solucao fundamental 3D da Equacao de Laplace (nabla^2 u* + delta = 0):
    !
    !   r              = ||x - xi||
    !   dr/dn          = ((x - xi) . n(x)) / r
    !   u*(xi, x)      = 1 / (4 * pi * r)
    !   q*(xi, x)      = du*/dn = -1 / (4 * pi * r^2) * (dr/dn)
    ! --------------------------------------------------------------------------
    pure subroutine fundamental_solution_laplace_3d(xi, xg, normal, u_star, q_star)
        real(dp), intent(in)  :: xi(3)       ! Ponto fonte / colocacao (xi)
        real(dp), intent(in)  :: xg(3)       ! Ponto campo / Gauss (x)
        real(dp), intent(in)  :: normal(3)   ! Vetor normal unitario externo em x
        real(dp), intent(out) :: u_star      ! Potencial fundamental u*(xi, x)
        real(dp), intent(out) :: q_star      ! Fluxo normal fundamental q*(xi, x)

        real(dp) :: r_vec(3), r, dr_dn

        r_vec = xg - xi
        r     = norm2(r_vec)
        dr_dn = dot_product(r_vec, normal) / r

        u_star =  1.0_dp / (FOUR_PI * r)
        q_star = -dr_dn  / (FOUR_PI * r * r)
    end subroutine fundamental_solution_laplace_3d


    ! --------------------------------------------------------------------------
    ! Integracao de Gauss padrao sobre um elemento regular (r > 0 em todo o
    ! elemento, isto e, quando o ponto fonte 'xi' nao pertence ao elemento).
    ! --------------------------------------------------------------------------
    pure subroutine integrate_regular_element(xi, ncone, eg, hw, gw)
        real(dp),                intent(in)  :: xi(3)
        integer,                 intent(in)  :: ncone
        type(elem_gauss_data_t), intent(in)  :: eg
        real(dp),                intent(out) :: hw(MAX_ELEM_NODES)
        real(dp),                intent(out) :: gw(MAX_ELEM_NODES)

        integer  :: gp, k
        real(dp) :: u_star, q_star, n_wjac

        hw = 0.0_dp
        gw = 0.0_dp

        do gp = 1, eg%n_gp
            call fundamental_solution_laplace_3d(xi, eg%xg(:, gp), eg%normal(:, gp), &
                                                 u_star, q_star)

            do k = 1, ncone
                n_wjac = eg%shape_fn(k, gp) * eg%weight_jac(gp)
                gw(k)  = gw(k) + u_star * n_wjac
                hw(k)  = hw(k) + q_star * n_wjac
            end do
        end do
    end subroutine integrate_regular_element


    ! --------------------------------------------------------------------------
    ! Integracao sobre um subtriangulo no espaco natural (xi1, xi2) cujo
    ! primeiro vertice (v1(1), v2(1)) coincide com o no singular 'local_node'.
    !
    ! REGULARIZACAO SINGULAR (Transformacao de Lachat-Watson / Coordenadas Polares):
    !   Mapeia-se o quadrado padrao [-1, 1]^2 (t1, t2) no subtriangulo
    !   colapsando a aresta s1 = 0 sobre o vertice singular V^(1):
    !     s1 = (t1 + 1)/2,   s2 = (t2 + 1)/2
    !     xi = (1 - s1)*V^(1) + s1*(1 - s2)*V^(2) + s1*s2*V^(3)
    !   O Jacobiano dessa transformacao e:
    !     d(xi1) d(xi2) = 0.25 * (t1 + 1) * Area_subtri * dt1 dt2
    !
    !   - Em [G]: como a distancia fisica r = O(s1) = O(t1 + 1) quando s1 -> 0,
    !     o fator (t1 + 1) do Jacobiano polar CANCELA analiticamente a
    !     singularidade fraca 1/r de u*, tornando o integrando suave para todos
    !     os nos k = 1..ncone (inclusive k = local_node).
    !   - Em [H]: para os termos fora da diagonal (k /= local_node), a funcao de
    !     forma satisfaz N_k(xi_singular) = 0 => N_k = O(r), o que somado ao
    !     Jacobiano polar O(r) regulariza completamente q* * N_k. Ja o termo
    !     diagonal (k = local_node) NAO precisa ser integrado aqui, pois H_ii
    !     sera obtido com precisao exata pela condicao de potencial constante.
    ! --------------------------------------------------------------------------
    pure subroutine integrate_polar_subtriangle(xi, local_node, ncone, elem_xyz, &
                                                area_xi, v1, v2, hw, gw)
        real(dp), intent(in)    :: xi(3)
        integer,  intent(in)    :: local_node
        integer,  intent(in)    :: ncone
        real(dp), intent(in)    :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp), intent(in)    :: area_xi
        real(dp), intent(in)    :: v1(3), v2(3)
        real(dp), intent(inout) :: hw(MAX_ELEM_NODES)
        real(dp), intent(inout) :: gw(MAX_ELEM_NODES)

        integer  :: i, j, k
        real(dp) :: s1, s2, xi1, xi2, jacobian, polar_weight, u_star, q_star, weight_k
        real(dp) :: x_gp(3), normal(3)
        real(dp) :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)

        do i = 1, 6
            s1 = 0.5_dp * (GAUSS_QUAD_PTS(i) + 1.0_dp)
            do j = 1, 6
                s2 = 0.5_dp * (GAUSS_QUAD_PTS(j) + 1.0_dp)

                ! Coordenadas intrinsecas no elemento pai
                xi1 = (1.0_dp - s1) * v1(1) + s1 * (1.0_dp - s2) * v1(2) + s1 * s2 * v1(3)
                xi2 = (1.0_dp - s1) * v2(1) + s1 * (1.0_dp - s2) * v2(2) + s1 * s2 * v2(3)

                call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                call surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                              x_gp, normal, jacobian)

                call fundamental_solution_laplace_3d(xi, x_gp, normal, u_star, q_star)

                ! Peso composto: Jacobiano superficial * Jacobiano polar * pesos de Gauss
                polar_weight = jacobian * (GAUSS_QUAD_PTS(i) + 1.0_dp) * area_xi &
                             * 0.25_dp * GAUSS_QUAD_WTS(i) * GAUSS_QUAD_WTS(j)

                do k = 1, ncone
                    weight_k = N_val(k) * polar_weight
                    gw(k)    = gw(k) + u_star * weight_k
                    if (k /= local_node) then
                        hw(k) = hw(k) + q_star * weight_k
                    end if
                end do
            end do
        end do
    end subroutine integrate_polar_subtriangle


    ! --------------------------------------------------------------------------
    ! Integracao singular sobre um elemento que contem o no de colocacao na
    ! posicao local 'local_node' (1..ncone).
    ! Subdivide o dominio intrinseco em subtriangulos irradiando do no singular:
    !   - Quadrilatero (quad9):
    !       * Vertices (1, 3, 5, 7)      -> 2 subtriangulos (area natural = 2.0)
    !       * Meios de aresta (2, 4, 6, 8) -> 3 subtriangulos
    !       * No central (9)             -> 4 subtriangulos (area natural = 1.0)
    !   - Triangulo (tri6):
    !       * Vertices (1, 2, 3)         -> 1 triangulo     (area natural = 0.5)
    !       * Meios de aresta (4, 5, 6)  -> 2 subtriangulos (area natural = 0.25)
    ! --------------------------------------------------------------------------
    pure subroutine integrate_singular_element(local_node, ncone, elem_xyz, hw, gw)
        integer,  intent(in)  :: local_node
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp), intent(out) :: hw(MAX_ELEM_NODES)
        real(dp), intent(out) :: gw(MAX_ELEM_NODES)

        ! Coordenadas naturais dos 9 nos do quadrilatero (quad9)
        real(dp), parameter :: QUAD_XI1(9) = [ &
            -1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp,  1.0_dp,  0.0_dp, -1.0_dp, -1.0_dp,  0.0_dp ]
        real(dp), parameter :: QUAD_XI2(9) = [ &
            -1.0_dp, -1.0_dp, -1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp,  1.0_dp,  0.0_dp,  0.0_dp ]

        ! Coordenadas naturais dos 6 nos do triangulo (tri6)
        real(dp), parameter :: TRI_XI1(6) = [ 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp ]
        real(dp), parameter :: TRI_XI2(6) = [ 0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp ]

        real(dp) :: cyc_xi1(15), cyc_xi2(15)
        real(dp) :: xi_colloc(3), v1(3), v2(3), area_xi
        integer  :: k, m

        hw = 0.0_dp
        gw = 0.0_dp

        xi_colloc = elem_xyz(:, local_node)

        if (ncone == 9) then
            ! Lista ciclica dos 8 nos de borda para indexar os subtriangulos
            cyc_xi1(1:8)  = QUAD_XI1(1:8)
            cyc_xi1(9:15) = QUAD_XI1(1:7)
            cyc_xi2(1:8)  = QUAD_XI2(1:8)
            cyc_xi2(9:15) = QUAD_XI2(1:7)

            v1(1) = QUAD_XI1(local_node)
            v2(1) = QUAD_XI2(local_node)

            select case (local_node)
            case (1, 3, 5, 7)
                area_xi = 2.0_dp
                do k = 1, 2
                    m = 2 * k
                    v1(2) = cyc_xi1(local_node + m)
                    v2(2) = cyc_xi2(local_node + m)
                    v1(3) = cyc_xi1(local_node + m + 2)
                    v2(3) = cyc_xi2(local_node + m + 2)
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, &
                                                     area_xi, v1, v2, hw, gw)
                end do

            case (2, 4, 6, 8)
                do k = 1, 3
                    m = 2 * k - 1
                    v1(2) = cyc_xi1(local_node + m)
                    v2(2) = cyc_xi2(local_node + m)
                    v1(3) = cyc_xi1(local_node + m + 2)
                    v2(3) = cyc_xi2(local_node + m + 2)
                    area_xi = 0.5_dp * ( v1(2)*v2(3) + v1(1)*v2(2) + v1(3)*v2(1) &
                                       - v1(2)*v2(1) - v1(3)*v2(2) - v1(1)*v2(3) )
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, &
                                                     area_xi, v1, v2, hw, gw)
                end do

            case (9)
                area_xi = 1.0_dp
                do k = 1, 4
                    m = 2 * k - 1
                    v1(2) = cyc_xi1(m)
                    v2(2) = cyc_xi2(m)
                    v1(3) = cyc_xi1(m + 2)
                    v2(3) = cyc_xi2(m + 2)
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, &
                                                     area_xi, v1, v2, hw, gw)
                end do
            end select

        else
            ! Elemento triangular quadratico (tri6)
            v1(1) = TRI_XI1(local_node)
            v2(1) = TRI_XI2(local_node)

            select case (local_node)
            case (1)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
            case (2)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
            case (3)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
            case (4)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
            case (5)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
            case (6)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, &
                                                 area_xi, v1, v2, hw, gw)
            end select
        end if
    end subroutine integrate_singular_element

end module bem_kernels


! ==============================================================================
! MODULO: bem_assembly
!   Montagem paralela (OpenMP) das matrizes globais de influencia [H] e [G] e
!   sub-rotina independente de aplicacao das condicoes de contorno para formar
!   o sistema algebrico linear real [A]{x} = {b}.
! ==============================================================================
module bem_assembly
    use, intrinsic :: iso_fortran_env, only: error_unit
    use bem_constants, only: dp, MAX_ELEM_NODES
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    use bem_kernels,   only: integrate_regular_element, integrate_singular_element
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Monta as matrizes globais de influencia [H] e [G] do sistema discretizado:
    !
    !     [H] {u} = [G] {q}
    !
    ! ESTRUTURA DAS MATRIZES:
    !   - Potencial {u}: continuo entre elementos adjacentes (1 valor escalar
    !     por no global j) => H_mat tem dimensao (n_nodes, n_nodes).
    !   - Fluxo normal {q} = du/dn: descontinuo em arestas e cantos onde o vetor
    !     normal externo n muda de direcao entre faces adjacentes => G_mat
    !     armazena coeficientes por no local k de cada elemento ie: dimensao
    !     (n_nodes, MAX_ELEM_NODES, n_elem).
    !
    ! CALCULO INDIRETO DA DIAGONAL H_ii (CONDICAO DE POTENCIAL CONSTANTE):
    !   Para qualquer campo de potencial uniforme u(x) = 1 em um dominio interno
    !   limitado Omega, o fluxo normal e identicamente nulo em todo o contorno
    !   (q = du/dn = 0), logo [H]{1} = {0}, resultando em:
    !
    !       H_ii = - sum_{j /= i} H_ij      (dominio interno limitado)
    !
    !   Esse procedimento determina simultaneamente o coeficiente de salto
    !   geometrico c(xi_i) (mesmo em arestas e vertices nao-suaves!) e o valor
    !   principal de Cauchy da integral singular de q*. Caso as normais apontem
    !   para o interior de uma cavidade (problema externo ilimitado, detectado
    !   por H_11 < 0 antes da correcao), a integral no infinito acrescenta +1:
    !
    !       H_ii = 1 - sum_{j /= i} H_ij    (dominio externo ilimitado)
    !
    ! PARALELISMO OPENMP:
    !   Cada thread calcula linhas completas independentes (no de colocacao
    !   'in_node') usando um buffer local privado 'h_row(:)', eliminando race
    !   conditions e false sharing entre linhas na memoria column-major.
    ! --------------------------------------------------------------------------
    subroutine assemble_hg_matrices(model, elem_gauss, H_mat, G_mat)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        real(dp),                intent(out) :: H_mat(:,:)
        real(dp),                intent(out) :: G_mat(:,:,:)

        integer  :: in_node, ie, k, m, ncone, local_node, global_node
        real(dp) :: xi(3), elem_xyz(3, MAX_ELEM_NODES)
        real(dp) :: hw(MAX_ELEM_NODES), gw(MAX_ELEM_NODES)
        real(dp), allocatable :: h_row(:)

        H_mat = 0.0_dp
        G_mat = 0.0_dp

        !$omp parallel default(none) &
        !$omp shared(model, elem_gauss, H_mat, G_mat) &
        !$omp private(in_node, ie, k, m, ncone, local_node, global_node, &
        !$omp         xi, elem_xyz, hw, gw, h_row)
        allocate(h_row(model%n_nodes))

        !$omp do schedule(dynamic)
        do in_node = 1, model%n_nodes
            xi    = model%node_coords(:, in_node)
            h_row = 0.0_dp

            do ie = 1, model%n_elem
                ncone = model%elem_num_nodes(ie)

                ! Verifica se o no de colocacao 'in_node' pertence ao elemento 'ie'
                local_node = 0
                do k = 1, ncone
                    if (model%elem_conn(k, ie) == in_node) then
                        local_node = k
                        exit
                    end if
                end do

                if (local_node > 0) then
                    ! Elemento singular: subdivisao em subtriangulos polares (Lachat-Watson)
                    elem_xyz = 0.0_dp
                    do m = 1, ncone
                        global_node    = model%elem_conn(m, ie)
                        elem_xyz(:, m) = model%node_coords(:, global_node)
                    end do
                    call integrate_singular_element(local_node, ncone, elem_xyz, hw, gw)
                else
                    ! Elemento regular: quadratura de Gauss com geometria pre-calculada
                    call integrate_regular_element(xi, ncone, elem_gauss(ie), hw, gw)
                end if

                ! Coeficientes de influencia de fluxo G_{in_node, k, ie}
                G_mat(in_node, 1:ncone, ie) = gw(1:ncone)

                ! Acumula apenas os termos fora da diagonal (global_node /= in_node)
                do k = 1, ncone
                    global_node = model%elem_conn(k, ie)
                    if (global_node /= in_node) then
                        h_row(global_node) = h_row(global_node) + hw(k)
                    end if
                end do
            end do

            ! Termo diagonal H_{ii} pela condicao de potencial constante:
            ! como h_row(in_node) = 0 ate aqui, sum(h_row) = sum_{j /= in_node} H_{in_node, j}
            h_row(in_node) = -sum(h_row)

            ! Copia unica da linha privada para a matriz global H_mat
            H_mat(in_node, :) = h_row
        end do
        !$omp end do

        deallocate(h_row)
        !$omp end parallel

        ! Correcao (+1 na diagonal) para dominios externos ilimitados
        if (H_mat(1, 1) < 0.0_dp) then
            do in_node = 1, model%n_nodes
                H_mat(in_node, in_node) = H_mat(in_node, in_node) + 1.0_dp
            end do
        end if
    end subroutine assemble_hg_matrices


    ! --------------------------------------------------------------------------
    ! Aplica as condicoes de contorno de Dirichlet (bc_type = 0) e Neumann
    ! (bc_type = 1) ao sistema [H]{u} = [G]{q}, rearranjando colunas entre a
    ! matriz de coeficientes [A] e o vetor de termos independentes {b}:
    !
    !     [A] {x} = {b}
    !
    !   - Se o no global j pertence a algum elemento com potencial prescrito
    !     (bc_type = 0): u_j e CONHECIDO (+H(:, j)*u_j vai para {b} com sinal
    !     trocado) e o fluxo q nos elementos com bc_type = 0 que contem j e a
    !     INCOGNITA x_j (+G(:, k, ie) vai para [A](:, j) com sinal trocado).
    !   - Caso todos os elementos conectados ao no j tenham fluxo prescrito
    !     (bc_type = 1): u_j e a INCOGNITA x_j (+H(:, j) permanece em [A](:, j)).
    !   - Em qualquer elemento com bc_type = 1: o fluxo q_{k, ie} e CONHECIDO,
    !     somando +G(:, k, ie) * q_{k, ie} diretamente ao lado direito {b}.
    ! --------------------------------------------------------------------------
    subroutine apply_boundary_conditions(model, H_mat, G_mat, A_mat, rhs)
        type(bem_model_t), intent(in)  :: model
        real(dp),          intent(in)  :: H_mat(:,:)
        real(dp),          intent(in)  :: G_mat(:,:,:)
        real(dp),          intent(out) :: A_mat(:,:)
        real(dp),          intent(out) :: rhs(:)

        logical,  allocatable :: is_u_prescribed(:)
        real(dp), allocatable :: u_prescribed(:)
        integer :: ie, k, j, ncone

        allocate(is_u_prescribed(model%n_nodes))
        allocate(u_prescribed(model%n_nodes))

        is_u_prescribed = .false.
        u_prescribed    = 0.0_dp
        A_mat           = 0.0_dp
        rhs             = 0.0_dp

        ! Passo 1: Identifica todos os nos com potencial prescrito (Dirichlet)
        do ie = 1, model%n_elem
            if (model%bc_type(ie) < 0 .or. model%bc_type(ie) > 1) then
                write(error_unit, '(A, I0, A, I0)') &
                    "ERRO: Codigo de condicao de contorno invalido no elemento ", &
                    ie, ": bc_type = ", model%bc_type(ie)
                error stop 1
            else if (model%bc_type(ie) == 0) then
                ncone = model%elem_num_nodes(ie)
                do k = 1, ncone
                    j = model%elem_conn(k, ie)
                    is_u_prescribed(j) = .true.
                    u_prescribed(j)    = model%bc_val(k, ie)
                end do
            end if
        end do

        if (.not. any(is_u_prescribed)) then
            write(error_unit, '(A)') &
                "AVISO: Nenhum no com potencial prescrito (bc_type = 0). " // &
                "Em dominios internos, o problema de Neumann puro para Laplace e singular!"
        end if

        ! Passo 2: Distribui as colunas de [H]{u} entre [A] e {b}
        do j = 1, model%n_nodes
            if (is_u_prescribed(j)) then
                rhs(:) = rhs(:) - H_mat(:, j) * u_prescribed(j)
            else
                A_mat(:, j) = A_mat(:, j) + H_mat(:, j)
            end if
        end do

        ! Passo 3: Distribui as colunas de [G]{q} entre [A] e {b}
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            if (model%bc_type(ie) == 0) then
                do k = 1, ncone
                    j = model%elem_conn(k, ie)
                    A_mat(:, j) = A_mat(:, j) - G_mat(:, k, ie)
                end do
            else
                do k = 1, ncone
                    rhs(:) = rhs(:) + G_mat(:, k, ie) * model%bc_val(k, ie)
                end do
            end if
        end do

        deallocate(is_u_prescribed, u_prescribed)
    end subroutine apply_boundary_conditions

end module bem_assembly


! ==============================================================================
! MODULO: bem_solver
!   Resolucao do sistema algebrico linear denso, real e nao-simetrico
!   [A]{x} = {b} utilizando a rotina DGESV da biblioteca LAPACK.
! ==============================================================================
module bem_solver
    use, intrinsic :: iso_fortran_env, only: error_unit
    use bem_constants, only: dp
    implicit none
    public :: solve_linear_system_lapack

    ! --------------------------------------------------------------------------
    ! Interface explicita Fortran 2008 para a rotina DGESV do LAPACK.
    !
    ! NOMENCLATURA DIDATICA DO LAPACK (D - GE - SV):
    !   - D  : Double precision real (real(real64), 64 bits)
    !   - GE : Matriz GEral densa e nao-simetrica (tipica do MEC por colocacao)
    !   - SV : Driver SolVer para [A]{X} = {B}, realizando fatoracao LU com
    !          pivoteamento parcial (P*A = L*U via DGETRF) seguida de solucao
    !          triangular direta e retroativa (via DGETRS) com BLAS Nivel 3.
    ! --------------------------------------------------------------------------
    interface
        subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            use, intrinsic :: iso_fortran_env, only: real64
            implicit none
            integer,      intent(in)    :: n       ! Ordem do sistema linear (n x n)
            integer,      intent(in)    :: nrhs    ! Numero de vetores do lado direito
            integer,      intent(in)    :: lda     ! Leading dimension de A
            integer,      intent(out)   :: ipiv(n) ! Permutacoes do pivoteamento parcial
            integer,      intent(in)    :: ldb     ! Leading dimension de B
            integer,      intent(out)   :: info    ! Codigo de retorno (0 = sucesso)
            real(real64), intent(inout) :: a(lda, *)
            real(real64), intent(inout) :: b(ldb, *)
        end subroutine dgesv
    end interface

contains

    ! --------------------------------------------------------------------------
    ! Resolve [A]{x} = {b} in-place via LAPACK DGESV e valida o codigo 'info'.
    !   - Entrada: 'A' = matriz do sistema, 'b' = vetor de lado direito.
    !   - Saida  : 'A' = fatores L e U,     'b' = vetor solucao {x}.
    ! --------------------------------------------------------------------------
    subroutine solve_linear_system_lapack(A, b, n)
        integer,  intent(in)    :: n
        real(dp), intent(inout) :: A(n, n)
        real(dp), intent(inout) :: b(n)

        integer, allocatable :: ipiv(:)
        integer              :: info

        allocate(ipiv(n))

        call dgesv(n, 1, A, n, ipiv, b, n, info)

        deallocate(ipiv)

        if (info < 0) then
            write(error_unit, '(A, I0, A)') &
                "ERRO LAPACK DGESV: Argumento na posicao ", -info, " possui valor invalido!"
            error stop 1
        else if (info > 0) then
            write(error_unit, '(A, I0, A, I0, A)') &
                "ERRO LAPACK DGESV: Matriz singular! Fator U(", info, ",", info, ") = 0."
            error stop 1
        end if
    end subroutine solve_linear_system_lapack

end module bem_solver


! ==============================================================================
! MODULO: bem_io_and_postproc
!   Leitura do arquivo de entrada (.dat), reconstrucao dos campos de contorno
!   {u} e {q}, avaliacao paralela do potencial nos pontos internos (c(xi) = 1)
!   e geracao dos arquivos de saida (.out detalhado e pot_flux.dat tabular).
! ==============================================================================
module bem_io_and_postproc
    use bem_constants, only: dp, MAX_ELEM_NODES
    use bem_types,     only: bem_model_t, elem_gauss_data_t
    use bem_kernels,   only: integrate_regular_element
    implicit none
    public

contains

    ! --------------------------------------------------------------------------
    ! Le os dados do modelo estacionario de Laplace 3D e aloca dinamicamente
    ! todos os arrays conforme as dimensoes exatas da malha.
    ! --------------------------------------------------------------------------
    subroutine read_input_file(unit_in, unit_out, model)
        integer,           intent(in)  :: unit_in, unit_out
        type(bem_model_t), intent(out) :: model

        integer :: i, ie, j, node_id, elem_id, max_adj

        write(unit_out, '(1X, 79("*"))')

        ! 1. Titulo do problema
        read(unit_in, '(A)') model%title
        write(unit_out, '(1X, A)') trim(model%title)

        ! 2. Parametros basicos da discretizacao: N, NE, L
        read(unit_in, *) model%n_nodes, model%n_elem, model%n_internal

        write(unit_out, 300) model%n_nodes, model%n_elem, model%n_internal
    300 format(//' DATA'//2X, &
               'NUMBER OF BOUNDARY NODES    =', I5/2X, &
               'NUMBER OF BOUNDARY ELEMENTS =', I5/2X, &
               'NUMBER OF INTERNAL POINTS   =', I5/)

        ! Alocacao dinamica sob medida
        allocate(model%node_coords(3, model%n_nodes))
        allocate(model%elem_num_nodes(model%n_elem))
        allocate(model%elem_conn(MAX_ELEM_NODES, model%n_elem))
        allocate(model%bc_type(model%n_elem))
        allocate(model%bc_val(MAX_ELEM_NODES, model%n_elem))
        allocate(model%node_elem_count(model%n_nodes))
        if (model%n_internal > 0) then
            allocate(model%internal_coords(3, model%n_internal))
        else
            allocate(model%internal_coords(3, 0))
        end if

        model%elem_conn = 0
        model%bc_val    = 0.0_dp

        ! 3. Coordenadas dos nos de contorno
        write(unit_out, '(//2X, "BOUNDARY NODES COORDINATES"///4X, &
                         &"NODE", 10X, "X", 18X, "Y", 17X, "Z"/)')
        do i = 1, model%n_nodes
            read(unit_in, *) node_id, model%node_coords(1, node_id), &
                                      model%node_coords(2, node_id), &
                                      model%node_coords(3, node_id)
        end do
        do i = 1, model%n_nodes
            write(unit_out, '(5X, I5, 3G19.7)') i, model%node_coords(:, i)
        end do

        ! 4. Conectividades dos elementos (6 nos para tri6 ou 9 nos para quad9)
        write(unit_out, '(//2X, "ELEMENT CONNECTIVITIES"///2X, &
                         &"ELEMENT", 1X, "NO.CON.", 24X, "NODES"/)')
        do i = 1, model%n_elem
            read(unit_in, *) elem_id, model%elem_num_nodes(elem_id), &
                             (model%elem_conn(j, elem_id), j = 1, model%elem_num_nodes(elem_id))
            write(unit_out, '(4X, I4, 4X, I2, 2X, 9(2X, I4))') &
                elem_id, model%elem_num_nodes(elem_id), &
                (model%elem_conn(j, elem_id), j = 1, model%elem_num_nodes(elem_id))
        end do

        ! 5. Condicoes de contorno escalares reais por elemento
        write(unit_out, '(//2X, "BOUNDARY CONDITIONS (0 = POTENTIAL PRESCRIBED, ", &
                         &"1 = NORMAL FLUX PRESCRIBED)"//1X, &
                         &"ELEMT.", 1X, "CODE", 26X, "PRESCRIBED VALUES"/)')
        do i = 1, model%n_elem
            read(unit_in, *) elem_id, model%bc_type(elem_id), &
                             (model%bc_val(j, elem_id), j = 1, model%elem_num_nodes(elem_id))
            write(unit_out, '(1X, I4, 4X, I2, 2X, 9(1X, G11.4))') &
                elem_id, model%bc_type(elem_id), &
                (model%bc_val(j, elem_id), j = 1, model%elem_num_nodes(elem_id))
        end do

        ! 6. Coordenadas dos pontos internos (quando n_internal > 0)
        if (model%n_internal > 0) then
            read(unit_in, *) ((model%internal_coords(j, i), j = 1, 3), i = 1, model%n_internal)
        end if

        ! 7. Mapeamento dinamico de adjacencia no -> elementos
        model%node_elem_count = 0
        do ie = 1, model%n_elem
            do j = 1, model%elem_num_nodes(ie)
                node_id = model%elem_conn(j, ie)
                model%node_elem_count(node_id) = model%node_elem_count(node_id) + 1
            end do
        end do

        max_adj = max(1, maxval(model%node_elem_count))
        allocate(model%node_elements(max_adj, model%n_nodes))
        model%node_elements   = 0
        model%node_elem_count = 0

        do ie = 1, model%n_elem
            do j = 1, model%elem_num_nodes(ie)
                node_id = model%elem_conn(j, ie)
                model%node_elem_count(node_id) = model%node_elem_count(node_id) + 1
                model%node_elements(model%node_elem_count(node_id), node_id) = ie
            end do
        end do
    end subroutine read_input_file


    ! --------------------------------------------------------------------------
    ! Reconstroi os vetores completos de potencial nodal {u} e fluxo normal por
    ! elemento {q} a partir da solucao {x} do sistema linear, e avalia em
    ! paralelo (OpenMP) o potencial nos pontos internos pela representacao
    ! integral de Green (com termo livre c(xi_p) = 1 no interior de Omega):
    !
    !   u(xi_p) = sum_{ie=1}^{NE} sum_{m=1}^{ncone} [ G_{pm}^{(ie)} q_m^{(ie)}
    !                                               - H_{pm}^{(ie)} u_{j(m,ie)} ]
    ! --------------------------------------------------------------------------
    subroutine recover_fields_and_internal_points(model, elem_gauss, sol_vec, &
                                                  potential, flux, internal_potential)
        type(bem_model_t),       intent(in)  :: model
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        real(dp),                intent(in)  :: sol_vec(:)
        real(dp),                intent(out) :: potential(:)
        real(dp),                intent(out) :: flux(:,:)
        real(dp),                intent(out) :: internal_potential(:)

        integer  :: ie, k, j, m, p, ncone, elem_j
        real(dp) :: hw(MAX_ELEM_NODES), gw(MAX_ELEM_NODES), u_sum, c_p

        potential          = sol_vec
        flux               = 0.0_dp
        internal_potential = 0.0_dp

        ! 1. Recupera o fluxo normal q(k, ie) em cada elemento
        do ie = 1, model%n_elem
            ncone = model%elem_num_nodes(ie)
            if (model%bc_type(ie) == 0) then
                ! Elemento de Dirichlet: a incognita resolvida em sol_vec(j) e o fluxo
                do k = 1, ncone
                    j = model%elem_conn(k, ie)
                    flux(k, ie) = sol_vec(j)
                end do
            else
                ! Elemento de Neumann: fluxo vem diretamente dos valores prescritos
                flux(1:ncone, ie) = model%bc_val(1:ncone, ie)
            end if
        end do

        ! 2. Restaura o potencial prescrito nos nos conectados a elementos Dirichlet
        do j = 1, model%n_nodes
            elem_loop: do k = 1, model%node_elem_count(j)
                elem_j = model%node_elements(k, j)
                if (model%bc_type(elem_j) == 0) then
                    do m = 1, model%elem_num_nodes(elem_j)
                        if (model%elem_conn(m, elem_j) == j) then
                            potential(j) = model%bc_val(m, elem_j)
                            exit elem_loop
                        end if
                    end do
                end if
            end do elem_loop
        end do

        ! 3. Avalia o potencial nos pontos internos (paralelizado com OpenMP).
        !    Aplica auto-regularizacao pela condicao de potencial constante
        !    (c_p = -sum H_int para dominios internos, somando +1 para externos),
        !    garantindo reproducao exata de campos constantes e reduzindo erros
        !    de quase-singularidade perto do contorno.
        if (model%n_internal <= 0) return

        !$omp parallel do default(none) &
        !$omp shared(model, elem_gauss, potential, flux, internal_potential) &
        !$omp private(p, ie, ncone, m, j, hw, gw, u_sum, c_p) &
        !$omp schedule(static)
        do p = 1, model%n_internal
            u_sum = 0.0_dp
            c_p   = 0.0_dp
            do ie = 1, model%n_elem
                ncone = model%elem_num_nodes(ie)
                call integrate_regular_element(model%internal_coords(:, p), ncone, &
                                               elem_gauss(ie), hw, gw)
                do m = 1, ncone
                    j     = model%elem_conn(m, ie)
                    u_sum = u_sum + gw(m) * flux(m, ie) - hw(m) * potential(j)
                    c_p   = c_p - hw(m)
                end do
            end do
            if (c_p < 0.5_dp) c_p = c_p + 1.0_dp
            internal_potential(p) = u_sum / c_p
        end do
        !$omp end parallel do
    end subroutine recover_fields_and_internal_points


    ! --------------------------------------------------------------------------
    ! Escreve os resultados finais nos dois arquivos de saida:
    !   1. unit_out (.out)        : Relatorio completo (nos, fluxos por elemento
    !                               e potenciais nos pontos internos).
    !   2. unit_pf (pot_flux.dat) : Tabela numerica comentada com '#' compativel
    !                               com numpy.loadtxt para pos-processamento.
    ! --------------------------------------------------------------------------
    subroutine write_results(unit_out, unit_pf, model, potential, flux, internal_potential)
        integer,           intent(in) :: unit_out, unit_pf
        type(bem_model_t), intent(in) :: model
        real(dp),          intent(in) :: potential(:)
        real(dp),          intent(in) :: flux(:,:)
        real(dp),          intent(in) :: internal_potential(:)

        integer  :: i, ie, k, j, n_adj, n_dirichlet, bc_code
        real(dp) :: q_dirichlet, q_all, q_export

        ! --- 1. Relatorio detalhado no arquivo principal (.out) ---
        write(unit_out, '(/1X, 79("*")/)')
        write(unit_out, '(18X, "STEADY-STATE 3D POTENTIAL RESULTS (LAPLACE)"/)')
        write(unit_out, '(1X, 79("*")//1X, "RESULTS"//2X, "BOUNDARY NODES"// &
                         &8X, "NODE", 12X, "X", 14X, "Y", 14X, "Z", 12X, "POTENTIAL"/)')

        do i = 1, model%n_nodes
            write(unit_out, '(7X, I5, 3(3X, G12.5), 5X, G16.9)') &
                i, model%node_coords(:, i), potential(i)
        end do

        write(unit_out, '(//2X, "BOUNDARY ELEMENTS"//12X, "ELEMENT", 10X, "NODE", &
                         &14X, "NORMAL FLUX"/)')
        do ie = 1, model%n_elem
            write(unit_out, '(/14X, I4)') ie
            do k = 1, model%elem_num_nodes(ie)
                j = model%elem_conn(k, ie)
                write(unit_out, '(28X, I5, 10X, G16.9)') j, flux(k, ie)
            end do
        end do

        if (model%n_internal > 0) then
            write(unit_out, '(//2X, "INTERNAL POINTS"//6X, "POINT", 11X, "X", &
                             &14X, "Y", 14X, "Z", 12X, "POTENTIAL"/)')
            do i = 1, model%n_internal
                write(unit_out, '(6X, I5, 3(3X, G12.5), 5X, G16.9)') &
                    i, model%internal_coords(:, i), internal_potential(i)
            end do
        end if

        write(unit_out, '(/1X, 79("*"))')

        ! --- 2. Tabela estruturada em pot_flux.dat para numpy.loadtxt ---
        write(unit_pf, '(A)') "# POTENCIAL3D - RESULTADOS NUMERICOS MEC 3D (EQUACAO DE LAPLACE)"
        write(unit_pf, '(A, I0, A, I0, A, I0)') &
            "# NOS_CONTORNO = ", model%n_nodes, &
            "  ELEMENTOS = ", model%n_elem, &
            "  PONTOS_INTERNOS = ", model%n_internal
        write(unit_pf, '(A)') "# POINT_TYPE : 0 = No de contorno, 1 = Ponto interno"
        write(unit_pf, '(A)') "# BC_CODE    : 0 = Dirichlet (u prescrito, q calculado), " // &
                              "1 = Neumann (q prescrito, u calculado), 2 = Ponto interno"
        write(unit_pf, '(A)') "# POINT_TYPE     ID  BC_CODE                 X" // &
                              "                 Y                 Z" // &
                              "              POTENTIAL                   FLUX"

        ! Exporta todos os nos de contorno
        do i = 1, model%n_nodes
            n_adj       = model%node_elem_count(i)
            n_dirichlet = 0
            q_dirichlet = 0.0_dp
            q_all       = 0.0_dp

            do j = 1, n_adj
                ie = model%node_elements(j, i)
                do k = 1, model%elem_num_nodes(ie)
                    if (model%elem_conn(k, ie) == i) then
                        q_all = q_all + flux(k, ie)
                        if (model%bc_type(ie) == 0) then
                            n_dirichlet = n_dirichlet + 1
                            q_dirichlet = q_dirichlet + flux(k, ie)
                        end if
                    end if
                end do
            end do

            if (n_dirichlet > 0) then
                ! No pertencente a contorno de Dirichlet: exporta o fluxo de reacao
                ! resolvido pelo MEC sobre os elementos com potencial prescrito.
                bc_code  = 0
                q_export = q_dirichlet / real(n_dirichlet, kind=dp)
            else
                bc_code = 1
                if (n_adj > 0) then
                    q_export = q_all / real(n_adj, kind=dp)
                else
                    q_export = 0.0_dp
                end if
            end if

            write(unit_pf, '(2X, I6, 3X, I6, 3X, I6, 3(1X, ES17.9E3), 2(1X, ES22.14E3))') &
                0, i, bc_code, model%node_coords(:, i), potential(i), q_export
        end do

        ! Exporta todos os pontos internos (FLUX = 0.0 por nao haver normal de contorno)
        do i = 1, model%n_internal
            write(unit_pf, '(2X, I6, 3X, I6, 3X, I6, 3(1X, ES17.9E3), 2(1X, ES22.14E3))') &
                1, i, 2, model%internal_coords(:, i), internal_potential(i), 0.0_dp
        end do
    end subroutine write_results

end module bem_io_and_postproc


! ==============================================================================
! PROGRAMA PRINCIPAL: potencial3d
!   Orquestra o fluxo linear de um solver estacionario de Elementos de Contorno
!   para a Equacao de Laplace 3D (conforme ilustrado em flowchart.py):
!     BEGIN -> INPUT -> GHMAT -> SOLVER -> INTER -> OUTPUT -> END
! ==============================================================================
program potencial3d
    use bem_constants,       only: dp, MAX_ELEM_NODES
    use bem_types,           only: bem_model_t, elem_gauss_data_t, free_bem_model
    use bem_geometry,        only: precompute_elements_gauss
    use bem_assembly,        only: assemble_hg_matrices, apply_boundary_conditions
    use bem_solver,          only: solve_linear_system_lapack
    use bem_io_and_postproc, only: read_input_file, recover_fields_and_internal_points, &
                                   write_results
    !$ use omp_lib,          only: omp_get_max_threads, omp_get_wtime
    implicit none

    character(len=256) :: file_in, file_out, file_pf
    integer            :: unit_in, unit_out, unit_pf, n_args, n_threads
    integer            :: clock_start, clock_end, clock_rate
    real(dp)           :: elapsed_sec
    !$ real(dp)        :: t_omp_start

    type(bem_model_t)                    :: model
    type(elem_gauss_data_t), allocatable :: elem_gauss(:)

    ! Matrizes globais de influencia, sistema linear e campos fisicos reais
    real(dp), allocatable :: H_mat(:,:)
    real(dp), allocatable :: G_mat(:,:,:)
    real(dp), allocatable :: A_mat(:,:)
    real(dp), allocatable :: rhs_sol(:)
    real(dp), allocatable :: potential(:)
    real(dp), allocatable :: flux(:,:)
    real(dp), allocatable :: internal_potential(:)

    ! Arquivos padrao (podem ser sobrescritos via linha de comando:
    !   ./potencial3d [entrada.dat] [saida.out] [pot_flux.dat])
    file_in  = "cube6b.dat"
    file_out = "cube6b.out"
    file_pf  = "pot_flux.dat"

    n_args = command_argument_count()
    if (n_args >= 1) call get_command_argument(1, file_in)
    if (n_args >= 2) call get_command_argument(2, file_out)
    if (n_args >= 3) call get_command_argument(3, file_pf)

    n_threads = 1
    !$ n_threads = omp_get_max_threads()

    call system_clock(clock_start, clock_rate)
    !$ t_omp_start = omp_get_wtime()

    write(*, '(A)')     " ============================================================"
    write(*, '(A)')     "  POTENCIAL3D - MEC 3D para Equacao de Laplace (Fortran 2008)"
    write(*, '(A, A)')  "  Arquivo de entrada     : ", trim(file_in)
    write(*, '(A, A)')  "  Arquivo de saida (.out): ", trim(file_out)
    write(*, '(A, A)')  "  Arquivo tabular (.dat) : ", trim(file_pf)
    write(*, '(A, I0)') "  Threads OpenMP ativas  : ", n_threads
    write(*, '(A)')     " ============================================================"

    ! Abertura segura com 'newunit' (Fortran 2008)
    open(newunit=unit_in,  file=trim(file_in),  status="old",     action="read")
    open(newunit=unit_out, file=trim(file_out), status="replace", action="write")
    open(newunit=unit_pf,  file=trim(file_pf),  status="replace", action="write")

    ! 1. INPUT: Leitura dos dados da malha, condicoes de contorno e pontos internos
    call read_input_file(unit_in, unit_out, model)
    write(*, '(A, I0, A, I0, A, I0, A)') &
        "  -> Malha lida: ", model%n_nodes, " nos, ", &
        model%n_elem, " elementos, ", model%n_internal, " pontos internos."

    ! Alocacao dinamica das matrizes do MEC e dos vetores de estado
    allocate(elem_gauss(model%n_elem))
    allocate(H_mat(model%n_nodes, model%n_nodes))
    allocate(G_mat(model%n_nodes, MAX_ELEM_NODES, model%n_elem))
    allocate(A_mat(model%n_nodes, model%n_nodes))
    allocate(rhs_sol(model%n_nodes))
    allocate(potential(model%n_nodes))
    allocate(flux(MAX_ELEM_NODES, model%n_elem))
    allocate(internal_potential(max(1, model%n_internal)))

    ! 2. GHMAT: Pre-calculo geometrico nos pontos de Gauss e montagem de [H] e [G]
    write(*, '(A)') "  -> Montando matrizes de influencia [H] e [G]..."
    call precompute_elements_gauss(model, elem_gauss)
    call assemble_hg_matrices(model, elem_gauss, H_mat, G_mat)

    ! 3. SOLVER: Aplicacao das condicoes de contorno e resolucao via LAPACK DGESV
    write(*, '(A)') "  -> Aplicando condicoes de contorno e resolvendo [A]{x} = {b} (DGESV)..."
    call apply_boundary_conditions(model, H_mat, G_mat, A_mat, rhs_sol)
    call solve_linear_system_lapack(A_mat, rhs_sol, model%n_nodes)

    ! 4. INTER: Reconstrucao de {u} e {q} no contorno e calculo nos pontos internos
    write(*, '(A)') "  -> Calculando campos finais no contorno e nos pontos internos..."
    call recover_fields_and_internal_points(model, elem_gauss, rhs_sol, &
                                            potential, flux, internal_potential)

    ! 5. OUTPUT: Escrita dos resultados em cube6b.out e pot_flux.dat
    call write_results(unit_out, unit_pf, model, potential, flux, internal_potential)

    ! Fechamento de arquivos e desalocacao completa da memoria dinamica
    close(unit_in)
    close(unit_out)
    close(unit_pf)

    deallocate(elem_gauss, H_mat, G_mat, A_mat, rhs_sol, potential, flux, internal_potential)
    call free_bem_model(model)

    call system_clock(clock_end)
    elapsed_sec = real(clock_end - clock_start, dp) / real(max(1, clock_rate), dp)
    !$ elapsed_sec = omp_get_wtime() - t_omp_start

    write(*, '(A, F10.4, A)') "  Concluido com sucesso em ", elapsed_sec, " s."

end program potencial3d
