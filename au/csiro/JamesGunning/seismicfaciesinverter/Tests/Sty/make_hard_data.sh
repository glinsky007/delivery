#!/bin/sh
# silly script to confect some "hard data", out of order
rm -f harddata.txt
for (( ep=1950; ep>=1920; ep-- ))
do
	for (( cdp=12470; cdp<=12500; cdp++ ))
	do
		for (( k=50; k>=5 ; k-- ))
		do	
			f=$((($cdp+$k)%3))
			echo $ep " " $cdp " " $k " " $f >> harddata.txt
		done	
    done		
done