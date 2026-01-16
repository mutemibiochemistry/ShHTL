#!/usr/bin/bash

work_dir=/home/musyokaworkmaster1/Desktop/maveruno/mds/
lig_dir=/home/musyokaworkmaster1/Desktop/maveruno/selected/
base_dir=/home/musyokaworkmaster1/Desktop/maveruno/
prot_dir=/home/musyokaworkmaster1/Desktop/maveruno/proteins/
temp_dir=/home/musyokaworkmaster1/Desktop/maveruno/templates/


cd ${work_dir}


for lig in $(cat ${lig_dir}lig.txt)
do
    lig=$lig
    for protein in $(cat ${prot_dir}prot.txt) 
    do
    	prot=$protein
    	folder=${prot}"_"${lig}
    	mkdir $folder
    	cd $folder
    	cp ${prot_dir}${prot}.pdb .
    	cp ${lig_dir}${lig}_GMX.* .
    	sed -i "s/${lig}.pdb.mol2/${lig}/" ${lig}"_GMX.gro"
    	sed -i "s/${lig}.pdb.mol2/${lig}/" ${lig}"_GMX.itp"
    	sed -i "s/${lig}.pdb.mol2/${lig}/" ${lig}"_GMX.top"
    	# Generate protein structure
    	gmx pdb2gmx -f ${prot}.pdb -o ${protein}_processed.gro -ff amber99sb-ildn -water tip3p -ignh
    	cp ${base_dir}itpsort2.pl .
    	# Sort ligand topology files
    	./itpsort2.pl ${lig}_GMX.itp ${lig}_GMX-sort.itp
    	
    	#perl ../../itpsort2.pl ptn_GMX.itp ptn_GMX-sort.itp
    
        cp ${temp_dir}* .
    	# Combine structure files
    	cp ${base_dir}combinegrofiles.py .
    	./combinegrofiles.py ${prot}_processed.gro ${lig}_GMX.gro 
    
    	# Update topology file
    	sed -i "/forcefield.itp/a\ \n; Include ligand topology\n#include \"${lig}_GMX-sort.itp\"" topol.top
    	echo "${lig}   1" >> topol.top
        
    	# Define the box and solvate
    	gmx editconf -f complex.gro -o newbox.gro -bt triclinic -d 1.65
    	gmx solvate -cp newbox.gro -cs spc216.gro -p topol.top -o solv.gro
    
    	# Energy minimization preparation
    	gmx grompp -f ./ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 5
    	echo "SOL" | gmx_mpi genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -conc 0.15 -neutral
    	gmx grompp -f ./em.mdp -c solv_ions.gro -p topol.top -o em.tpr -maxwarn 5
    	gmx mdrun -v -deffnm em
    
    	cd ${work_dir}
    	echo ${work_dir}
    done
done

