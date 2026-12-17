export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 tolall.py SET_full763
for c in AA15_full AA15_200 GH15_200; do python3 tolall.py $c ds reg dd ps xs dT db; done
python3 tolall.py SET_full ps xs dT db ddm
