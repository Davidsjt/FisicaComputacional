program proyecto01
  implicit none
  integer, parameter :: dp = kind(1.0d0)
  integer :: N, Nmax, i, unit, idx, iostat_var
  real(dp) :: m, k, b, x0, v0, h, tmax
  real(dp), allocatable :: t(:), x(:), v(:), E(:), Edis(:)
  real(dp), allocatable :: b_list(:)
  real(dp) :: a, residuo
  real(dp), dimension(3) :: tf_list, Edis_at_tf
  real(dp) :: E_mech0, E_mech_last, Edis_last
  character(len=100) :: out_all = "resultados_todos.dat"
  character(len=100) :: summary_file = "summary.csv"

  m    = 0.5_dp
  k    = 4.0_dp
  x0   = 1.0_dp
  v0   = 0.0_dp
  h    = 1.0e-3_dp
  tmax = 5.0_dp
  allocate(b_list(3))
  b_list = (/ 0.5_dp, 2.0_dp*sqrt(k*m), 3.0_dp /)  ! sub, crítico, sobre

  tf_list = (/ 1.0_dp, 2.0_dp, 5.0_dp /)

  ! Preparamos archivo combinado y resumen (sobrescribe si existe)
  open(newunit=unit, file=out_all, status="replace", action="write", iostat=iostat_var)
  if (iostat_var /= 0) then
     write(*,*) "ERROR: No se pudo abrir file ", trim(out_all)
     stop
  end if
  write(unit,'(A)') "# b    t    x    v    E_mech    E_dis"
  close(unit)

  open(newunit=unit, file=summary_file, status="replace", action="write", iostat=iostat_var)
  if (iostat_var /= 0) then
     write(*,*) "ERROR: No se pudo abrir file ", trim(summary_file)
     stop
  end if
  write(unit,'(A)') "b,E_dis(1s),E_dis(2s),E_dis(5s),E_mech0,residuo"
  close(unit)

  ! Loop sobre b (uso de DO normal para evitar restricciones de DO CONCURRENT)
  do idx = 1, size(b_list)
     b = b_list(idx)

     ! número de pasos y arrays
     Nmax = int( tmax / h )    ! número de pasos (truncamos)
     N = Nmax + 1
     if (allocated(t)) then
        deallocate(t,x,v,E,Edis)
     end if
     allocate(t(N), x(N), v(N), E(N), Edis(N))

     ! Inicialización del tiempo y condiciones iniciales
     do i=1,N
        t(i) = real(i-1, dp) * h
     end do
     x(1) = x0
     v(1) = v0
     E(1) = 0.5_dp*m*v(1)**2 + 0.5_dp*k*x(1)**2
     Edis(1) = 0.0_dp

     ! Integración explícita (ecuaciones 1.54 y 1.55)
     do i = 1, N-1
        a = - (b/m) * v(i) - (k/m) * x(i)
        x(i+1) = x(i) + v(i)*h + 0.5_dp * a * h*h
        v(i+1) = v(i) + a*h
        E(i+1) = 0.5_dp*m*v(i+1)**2 + 0.5_dp*k*x(i+1)**2
        ! energía disipada incremental (trapecio sobre v^2) multiplicada por b
        Edis(i+1) = Edis(i) + 0.5_dp*(v(i)**2 + v(i+1)**2) * (t(i+1)-t(i)) * b
     end do

     E_mech0 = E(1)
     E_mech_last = E(N)
     Edis_last = Edis(N)
     residuo = E_mech0 - (E_mech_last + Edis_last)

     ! Guardar datos en archivo combinado (append)
     open(newunit=unit, file=out_all, status="old", action="write", position="append", iostat=iostat_var)
     if (iostat_var /= 0) then
        write(*,*) "ERROR: No se pudo abrir ", trim(out_all), " para append"
        stop
     end if
     do i=1,N
        write(unit,'(6ES18.10)') b, t(i), x(i), v(i), E(i), Edis(i)
     end do
     close(unit)

     ! Calcular Edis en los tf de interés (si tf no coincide con mesh, hacemos aproximación lineal en el último segmento)
     call compute_Edis_at_times(t, v, b, tf_list, Edis_at_tf)

     ! escribir resumen
     open(newunit=unit, file=summary_file, status="old", action="write", position="append", iostat=iostat_var)
     if (iostat_var /= 0) then
        write(*,*) "ERROR: No se pudo abrir ", trim(summary_file), " para append"
        stop
     end if
     write(unit,'(6(F15.8))') b, Edis_at_tf(1), Edis_at_tf(2), Edis_at_tf(3), E_mech0, residuo
     close(unit)

     write(*,'(A,F12.6,A,F12.6)') "b = ", b, "   E_dis(5s) = ", Edis_last
     write(*,'(A,F12.6,A,F12.6)') "      E_mech0 = ", E_mech0, "   residuo = ", residuo

  end do

  write(*,*) "Simulaciones completadas. Archivos generados:"
  write(*,*) " -", trim(out_all)
  write(*,*) " -", trim(summary_file)

contains

  subroutine compute_Edis_at_times(t, v, b, tf_list, out_Edis)
    implicit none
    real(dp), intent(in) :: t(:), v(:), b
    real(dp), intent(in) :: tf_list(:)
    real(dp), intent(out) :: out_Edis(size(tf_list))
    integer :: i, j, Nloc
    real(dp) :: tf, dt, v_i, v_ip1, v_tf, integ_segment

    Nloc = size(t)
    do j = 1, size(tf_list)
       tf = tf_list(j)
       if (tf <= t(1)) then
          out_Edis(j) = 0.0_dp
          cycle
       end if
       out_Edis(j) = 0.0_dp
       do i = 1, Nloc-1
          if (t(i+1) <= tf + 1.0e-15_dp) then
             out_Edis(j) = out_Edis(j) + 0.5_dp*(v(i)**2 + v(i+1)**2)*(t(i+1)-t(i))*b
          else
             dt = tf - t(i)
             if (dt <= 0.0_dp) exit
             v_i = v(i)
             v_ip1 = v(i+1)
             v_tf = v_i + (v_ip1 - v_i) * (dt / (t(i+1)-t(i)))
             integ_segment = 0.5_dp * (v_i**2 + v_tf**2) * dt
             out_Edis(j) = out_Edis(j) + integ_segment * b
             exit
          end if
       end do
    end do
  end subroutine compute_Edis_at_times

end program proyecto01


