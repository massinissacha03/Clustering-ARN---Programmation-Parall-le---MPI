#!/bin/bash

BIN="./floyd_mpi"
DENSITY="0.5"
OUTFILE="floyd_results.csv"


N_VALUES=(36 180 360 720 1440 2880 4096 16384)
P_VALUES=(4 9 16)

echo "Fichier résultats : $OUTFILE"
> "$OUTFILE"
for n in "${N_VALUES[@]}"; do

  echo ">>> Run Floyd séquentiel : n=$n, densité=$DENSITY"
  $BIN random $n $DENSITY csv >> "$OUTFILE"
  

  for p in 4 16; do
    echo ">>> Run Floyd : n=$n, p=$p, densité=$DENSITY"
    
    if [ $p -eq 16 ]; then
      mpirun --oversubscribe -np $p $BIN random $n $DENSITY csv >> "$OUTFILE"
    else
      mpirun -np $p $BIN random $n $DENSITY csv >> "$OUTFILE"
    fi
  done
done

echo ">>> fin du script , résultats dans $OUTFILE"
echo ">>> Lancement du script Python"
python3 plot_floyd.py "$OUTFILE"