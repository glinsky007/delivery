#!/bin/sh
# simple script to view using SU tools
# usage example : 

# view inversion_image.label.bin 

# Endian-proof things..
SB=swapbytes
if uname -m | grep i86 > /dev/null; then
SB='swapbytes format=1'
fi

cat $1 | $SB | ximage blockinterp=1 n1=126 n2=15 legend=1 x2beg=1
