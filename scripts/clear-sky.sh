#!/usr/bin/env bash

HOME=$PWD


## ---- Sorting out satellite data

SATDIR=/dmidata/projects/energivejr-data/rmin_test_data
OUTDIR=$HOME/out


echo "Hello from clear sky rmin" 

# mkdir -p $OUTDIR

# ## ---- Times

# # of the test data
# year=2026
# month=05
# day=20

# for hour in 12 # or put a list here
# do 
    
#     for minute in 00 # or put a list here 
#     do 

#         echo "Hello elloise!!" 

#         rm file-list.txt
#         date=$hour$minute

#         for lday in 1 2 3 4 5 #6 7 8 9 10 11 12 13 14 15 16 17 18
#         do 
#             timestamp=$(date -d "${year}-${month}-${day} ${lday} day ago" +%Y%m%d)${hour}${minute}

# 	        filename="mtg_fci_fdss_1km-vis_06-"$timestamp"00-"*"00.nc"
#             ls $SATDIR/$filename >> file-list.txt

#         done

#     done

# done


# export HOME="$HOME"
# export OUT="$OUTDIR"
# export FILE_LIST="$HOME/file-list.txt"  

# ## ---- Compile the C++ code

# BUILD=$HOME/build_clear
# rm -rf $BUILD
# mkdir -p $BUILD
# cd $BUILD
# cmake .. 
# cmake --build . 

# export OMP_NUM_THREADS=8
# ./clearsky

# echo "Done!"
# cd ..