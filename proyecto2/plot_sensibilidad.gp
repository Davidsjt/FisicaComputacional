set terminal pngcairo size 1000,700 enhanced font 'Arial,12'
set output 'grafica_sensibilidad.png'
set title 'Sensibilidad a condiciones iniciales'
set xlabel 'Tiempo (t)'
set ylabel 'Delta x1 = |x1_a - x1_b|'
set grid
set logscale y
set key top right
plot 'salida_sensibilidad.dat' using 1:2 with lines lw 1 title '|x1 - x1''|'
