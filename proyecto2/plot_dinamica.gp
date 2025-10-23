 set terminal pngcairo size 1000,600
 set output 'grafica_dinamica.png'
 set multiplot layout 1,2 title 'Dinámica del Péndulo Forzado'
 set xlabel 'Tiempo (t)'
 set ylabel 'Ángulo (x1)'
 plot 'salida_dinamica.dat' using 1:2 with lines lc rgb 'blue' title 'θ(t)'
 set xlabel 'Ángulo (x1)'
 set ylabel 'Velocidad Angular (x2)'
 plot 'salida_dinamica.dat' using 2:3 with lines lc rgb 'red' title 'Espacio Fase'
 unset multiplot
