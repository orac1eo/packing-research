set -e
c++ -std=c++17 -O3 experiments/r17c/calibration/branch.cpp -o /tmp/r17c_branch
PYTHONPATH=experiments:experiments/r17c OPENBLAS_NUM_THREADS=1 .venv/bin/python experiments/r17c/calibration/calibrate.py 3 > /tmp/r17c_in
for k in 2 3 4 6 8; do
    echo $k
    (for i in $(seq 0 14); do if test $i = 1; then echo 0 0 $k; else echo $((2*k)) $((2*k)) $k; fi; done; tail -n +16 /tmp/r17c_in) | time timeout 8 /tmp/r17c_branch
done
