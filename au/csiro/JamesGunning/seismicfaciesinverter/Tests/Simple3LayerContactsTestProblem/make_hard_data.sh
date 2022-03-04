#!/bin/sh
# silly script to confect some "hard data", out of order
rm -f harddata_big.txt
for (( tracl=8; tracl>=3; tracl-- ))
do
	for (( k=40; k>=15 ; k-- ))
	do	
		f=$((($tracl+$k)%4))
		echo $tracl " 0 " $k " " $f >> harddata_big.txt		
    done		
done
for (( tracl=12; tracl>=12; tracl-- ))
do
	for (( k=80; k>=55 ; k-- ))
	do	
		f=$((($k)%4))
		echo $tracl " 0 " $k " " $f >> harddata_big.txt		
    done		
done