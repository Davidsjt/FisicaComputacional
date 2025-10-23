program pendulo_dinamica
    implicit none
    integer :: n, i, s
    real(8) :: t0, x10, x20, x30, h
    real(8) :: nu, tau, f, t_i, tt
    real(8), allocatable :: t(:), x(:,:), k(:,:)
    real(8) :: xt(3)
    integer :: ios

    ! --- Lectura de parámetros desde input_data.inp ---
    call leer_parametros(n, t0, x10, x20, x30, h, nu, tau, f)

    print *, 'Parámetros leídos correctamente:'
    print *, 'n=', n, '  h=', h, '  nu=', nu, '  tau=', tau, '  f=', f

    allocate(t(n))
    allocate(x(n,3))
    allocate(k(4,3))

    ! --- Condiciones iniciales ---
    t(1) = t0
    x(1,:) = [x10, x20, x30]

    ! --- Integración por Runge-Kutta de 4º orden ---
    do i = 2, n
        t_i = t(i-1)
        do s = 1, 4
            select case(s)
            case(1)
                xt = x(i-1,:)
                tt = t_i
            case(2,3)
                xt = x(i-1,:) + 0.5d0*h*k(s-1,:)
                tt = t_i + 0.5d0*h
            case(4)
                xt = x(i-1,:) + h*k(s-1,:)
                tt = t_i + h
            end select

            k(s,1) = fun1(xt(1), xt(2), xt(3), tt, nu, tau, f)
            k(s,2) = fun2(xt(1), xt(2), xt(3), tt, nu, tau, f)
            k(s,3) = fun3(xt(1), xt(2), xt(3), tt, nu, tau, f)
        end do

        x(i,:) = x(i-1,:) + (h/6.d0)*(k(1,:) + 2.d0*k(2,:) + 2.d0*k(3,:) + k(4,:))
        t(i) = t(i-1) + h
    end do

    ! --- Guardar resultados ---
    call guardar_resultados('salida_dinamica.dat', t, x, n)

    print *, 'Archivo "salida_dinamica.dat" generado correctamente.'
    print *, 'Creando gráfico con Gnuplot...'

    call graficar_con_gnuplot()

contains

    ! --- Funciones del sistema ---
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

    ! --- Leer parámetros desde input_data.inp ---
    subroutine leer_parametros(n, t0, x10, x20, x30, h, nu, tau, f)
        implicit none
        integer, intent(out) :: n
        real(8), intent(out) :: t0, x10, x20, x30, h, nu, tau, f
        character(len=256) :: line
        integer :: unit, ios

        open(newunit=unit, file='input_data.inp', status='old')
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            if (trim(line) == "" .or. line(1:1) == "#") cycle
            read(line, *) n, t0, x10, x20, x30, h
            exit
        end do
        do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            if (trim(line) == "" .or. line(1:1) == "#") cycle
            read(line, *) nu, tau, f
            exit
        end do
        close(unit)
    end subroutine leer_parametros

    ! --- Guardar resultados ---
    subroutine guardar_resultados(nombre, t, x, n)
        character(len=*), intent(in) :: nombre
        real(8), intent(in) :: t(:), x(:,:)
        integer, intent(in) :: n
        integer :: i, unit

        open(newunit=unit, file=nombre, status='replace')
        do i = 1, n
            write(unit, '(F12.6,3(1X,F12.6))') t(i), x(i,1), x(i,2), x(i,3)
        end do
        call flush(unit)
        close(unit)
    end subroutine guardar_resultados

    ! --- Llamar a Gnuplot ---
    subroutine graficar_con_gnuplot()
        integer :: ios
        open(unit=10, file="plot_dinamica.gp", status="replace")
        write(10,*) "set terminal pngcairo size 1000,600"
        write(10,*) "set output 'grafica_dinamica.png'"
        write(10,*) "set multiplot layout 1,2 title 'Dinámica del Péndulo Forzado'"
        write(10,*) "set xlabel 'Tiempo (t)'"
        write(10,*) "set ylabel 'Ángulo (x1)'"
        write(10,*) "plot 'salida_dinamica.dat' using 1:2 with lines lc rgb 'blue' title 'θ(t)'"
        write(10,*) "set xlabel 'Ángulo (x1)'"
        write(10,*) "set ylabel 'Velocidad Angular (x2)'"
        write(10,*) "plot 'salida_dinamica.dat' using 2:3 with lines lc rgb 'red' title 'Espacio Fase'"
        write(10,*) "unset multiplot"
        close(10)
        call system("gnuplot plot_dinamica.gp")
        print *, 'Gráfico guardado como grafica_dinamica.png'
    end subroutine graficar_con_gnuplot

end program pendulo_dinamica

