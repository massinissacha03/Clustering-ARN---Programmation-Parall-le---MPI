#!/bin/bash
BIN="./bin/arn_mpi"
OUTFILE="arnapp_results.csv"
# Valeurs a tester
N_VALUES=(10 36 180 360 500 720 1440 2000 2880)
P_VALUES=(1 4 9 16)
K_VALUES=(4 8 10)
EPSILON_VALUES=(10 30 70 80 100 150)
echo "Fichier résultats : $OUTFILE"
> "$OUTFILE"
for n in "${N_VALUES[@]}"; do
  for k in "${K_VALUES[@]}"; do
    for epsilon in "${EPSILON_VALUES[@]}"; do
      for p in "${P_VALUES[@]}"; do
        
        # Calculer q = sqrt(p)
        if [ $p -eq 1 ]; then
          q=1
        elif [ $p -eq 4 ]; then
          q=2
        else
          q=4
        fi
        
        # Vérifier si n est divisible par q
        if [ $((n % q)) -ne 0 ]; then
          echo ">>> Skip n=$n, p=$p : n pas divisible par q=$q"
          continue
        fi
        
        dataset="../data/dataset_${n}.fa"
        
        echo ">>> Run ARN app : n=$n, k=$k, epsilon=$epsilon, p=$p"
        
        if [ $p -eq 16 ]; then
          mpirun --oversubscribe -np $p $BIN $dataset $k $epsilon csv >> "$OUTFILE"
        else
          mpirun -np $p $BIN $dataset $k $epsilon csv >> "$OUTFILE"
        fi
        
      done
    done
  done
done

python3 plot_arn.py "$OUTFILE"