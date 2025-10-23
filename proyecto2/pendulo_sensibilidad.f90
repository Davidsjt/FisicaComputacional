program pendulo_sensibilidad
    implicit none
    integer :: n, i, s
    real(8) :: t0, x10, x20, x30, h
    real(8) :: nu, tau, f, t_i, tt
    real(8), allocatable :: t(:)
    real(8), allocatable :: x_a(:,:), x_b(:,:), k_a(:,:), k_b(:,:)
    real(8) :: xt(3)
    real(8), allocatable :: delta_x1(:)

    ! --- Lectura de parámetros ---
    call leer_parametros(n, t0, x10, x20, x30, h, nu, tau, f)

    print *, 'Parámetros leídos correctamente:'
    print '(A,I8,4(A,ES12.6))', ' n=', n, '  h=', h, '  nu=', nu, '  tau=', tau, '  f=', f

    allocate(t(n))
    allocate(x_a(n,3))
    allocate(x_b(n,3))
    allocate(k_a(4,3))
    allocate(k_b(4,3))
    allocate(delta_x1(n))

    ! --- Condiciones iniciales ---
    x_a(1,:) = [x10, x20, x30]
    x_b(1,:) = [x10 + 1.0d-4, x20, x30]
    t(1) = t0

    ! Inicializar k's a cero (buena práctica)
    k_a = 0.d0
    k_b = 0.d0

    ! --- Integración simultánea ---
    do i = 2, n
        t_i = t(i-1)
        call rk4_paso(x_a(i-1,:), k_a, h, t_i, nu, tau, f, x_a(i,:))
        call rk4_paso(x_b(i-1,:), k_b, h, t_i, nu, tau, f, x_b(i,:))
        t(i) = t(i-1) + h
    end do

    ! --- Diferencia absoluta entre trayectorias ---
    delta_x1 = abs(x_a(:,1) - x_b(:,1))

    ! --- Guardar resultados ---
    call guardar_sensibilidad('salida_sensibilidad.dat', t, delta_x1, n)

    print *, 'Archivo "salida_sensibilidad.dat" generado correctamente.'
    print *, 'Creando gráfico con Gnuplot...'

    call graficar_sensibilidad()

contains

    subroutine rk4_paso(xi, k, h, ti, nu, tau, f, xf)
        real(8), intent(in) :: xi(3), h, ti, nu, tau, f
        real(8), intent(out) :: xf(3)
        real(8), intent(inout) :: k(4,3)
        real(8) :: xt(3), tt
        integer :: s

        do s = 1, 4
            select case(s)
            case(1)
                xt = xi
                tt = ti
            case(2,3)
                xt = xi + 0.5d0*h*k(s-1,:)
                tt = ti + 0.5d0*h
            case(4)
                xt = xi + h*k(s-1,:)
                tt = ti + h
            end select

            k(s,1) = fun1(xt(1), xt(2), xt(3), tt, nu, tau, f)
            k(s,2) = fun2(xt(1), xt(2), xt(3), tt, nu, tau, f)
            k(s,3) = fun3(xt(1), xt(2), xt(3), tt, nu, tau, f)
        end do

        xf = xi + (h/6.d0)*(k(1,:) + 2.d0*k(2,:) + 2.d0*k(3,:) + k(4,:))
    end subroutine rk4_paso

    real(8) function fun1(x1, x2, x3, t, nu, tau, f)
        real(8), intent(in) :: x1, x2, x3, t, nu, tau, f
        fun1 = x2
    end function fun1

    real(8) function fun2(x1, x2, x3, t, nu, tau, f)
        real(8), intent(in) :: x1, x2, x3, t, nu, tau, f
        fun2 = -nu*x2 - sin(x1) + tau*sin(x3)
    end function fun2

    real(8) function fun3(x1, x2, x3, t, nu, tau, f)
        real(8), intent(in) :: x1, x2, x3, t, nu, tau, f
        fun3 = 2.d0*acos(-1.d0)*f
    end function fun3

   subroutine leer_parametros(n, t0, x10, x20, x30, h, nu, tau, f)
    implicit none
    integer, intent(out) :: n
    real*8, intent(out) :: t0, x10, x20, x30, h, nu, tau, f
    character(len=200) :: linea
    integer :: ios, unit

    unit = 10
    open(unit, file='input_data.inp', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        print *, 'Error: no se pudo abrir input_data.inp'
        stop
    endif

    ! Saltar la primera línea de comentarios
    read(unit,'(A)',iostat=ios) linea

    ! Leer los primeros 6 valores numéricos
    read(unit,*,iostat=ios) n, t0, x10, x20, x30, h
    if (ios /= 0) then
        print *, 'Error al leer los primeros parámetros'
        stop
    endif

    ! Saltar la línea de comentarios de la segunda parte
    read(unit,'(A)',iostat=ios) linea

    ! Leer los parámetros físicos
    read(unit,*,iostat=ios) nu, tau, f
    if (ios /= 0) then
        print *, 'Error al leer los parámetros físicos'
        stop
    endif

    close(unit)

    print *, 'Parámetros leídos correctamente:'
    print '(A,I7,5X,A,ES12.5)', 'n=', n, 'h=', h
    print '(A,ES12.5,3X,A,ES12.5,3X,A,ES12.5)', 'nu=', nu, 'tau=', tau, 'f=', f
end subroutine leer_parametros


    subroutine guardar_sensibilidad(nombre, t, delta, n)
        character(len=*), intent(in) :: nombre
        real(8), intent(in) :: t(:), delta(:)
        integer, intent(in) :: n
        integer :: i, unit

        open(newunit=unit, file=nombre, status='replace', action='write')
        do i = 1, n
            write(unit, '(F12.6,1X,E12.5)') t(i), delta(i)
        end do
        call flush(unit)
        close(unit)
    end subroutine guardar_sensibilidad

    subroutine graficar_sensibilidad()
        integer :: gpunit, ios
        open(newunit=gpunit, file="plot_sensibilidad.gp", status="replace", action="write", iostat=ios)
        if (ios /= 0) then
            print *, 'Error: no se pudo crear plot_sensibilidad.gp'
            return
        end if

        write(gpunit, '(A)') "set terminal pngcairo size 1000,700 enhanced font 'Arial,12'"
        write(gpunit, '(A)') "set output 'grafica_sensibilidad.png'"
        write(gpunit, '(A)') "set title 'Sensibilidad a condiciones iniciales'"
        write(gpunit, '(A)') "set xlabel 'Tiempo (t)'"
        write(gpunit, '(A)') "set ylabel 'Delta x1 = |x1_a - x1_b|'"
        write(gpunit, '(A)') "set grid"
        write(gpunit, '(A)') "set logscale y"
        write(gpunit, '(A)') "set key top right"
        write(gpunit, '(A)') "plot 'salida_sensibilidad.dat' using 1:2 with lines lw 1 title '|x1 - x1''|'"
        close(gpunit)

        call system("gnuplot plot_sensibilidad.gp")
        print *, 'se habrá creado "grafica_sensibilidad.png"'
    end subroutine graficar_sensibilidad

end program pendulo_sensibilidad

