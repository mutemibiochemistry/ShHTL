#!/usr/bin/bash

work_dir=/home/musyokaworkmaster1/Desktop/maveruno/mds/apo/
#lig_dir=/home/musyokaworkmaster1/Desktop/maveruno/selected/
base_dir=/home/musyokaworkmaster1/Desktop/maveruno/
prot_dir=/home/musyokaworkmaster1/Desktop/maveruno/proteins/
temp_dir=/home/musyokaworkmaster1/Desktop/maveruno/tempapo/


cd ${work_dir}

for protein in $(cat ${prot_dir}prot.txt) 
do
	prot=$protein
	folder=${prot}
	mkdir $folder
	cd $folder
	cp ${prot_dir}${prot}.pdb .
	cp ${lig_dir}${lig}_GMX.* .
	# Generate protein structure
	gmx pdb2gmx -f ${prot}.pdb -o ${protein}_processed.gro -ff amber99sb-ildn -water tip3p -ignh
	cp ${temp_dir}* .
	# Define the box and solvate
	gmx editconf -f ${protein}_processed.gro -o newbox.gro -bt triclinic -d 1.65
	gmx solvate -cp newbox.gro -cs spc216.gro -p topol.top -o solv.gro

	# Energy minimization preparation
	gmx grompp -f ./ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 5
	echo "SOL" | gmx_mpi genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -conc 0.15 -neutral
	gmx grompp -f ./em.mdp -c solv_ions.gro -p topol.top -o em.tpr -maxwarn 5
	gmx mdrun -v -deffnm em

	cd ${work_dir}
	echo ${work_dir}
done
