export OMP_NUM_THREADS=1
for c in SET_full SET_200; do python3 clock.py $c; done
