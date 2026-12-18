export OMP_NUM_THREADS=1
for c in SET_full AA15_200 SET_200 SET_full763; do python3 clock.py $c; done
