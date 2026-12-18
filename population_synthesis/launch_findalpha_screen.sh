#!/bin/bash

names=(
    B1534+12
    B1913+16
    J0509+3801
    J0653+0443
    J0737-3039A
    J1208-5936
    J1756-2251
    J1757-1854
    J1846-0513
    J1856-0039
    J1906+0746
    J1913+1102
    J1946+2052
)

names_2=(    
   J1906+0746
	)



for name in "${names_2[@]}"; do
    echo "Starting $name"

    screen -dmS "alpha_${name}" bash -c \
        "singularity exec -B /fpra /fpra/mkat/01/users/kgrunthal/kathrin_docker.sif python find_alpha.py '$name' > '${name}.log' 2>&1"
done

echo "All jobs launched!"
