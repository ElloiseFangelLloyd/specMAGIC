#!/usr/bin/env bash

HOME=$PWD


## ---- Sorting out satellite data

SATDIR=/dmidata/projects/energivejr-data/rmin_test_data
OUTDIR=$HOME/out


echo "Hello from clear sky rmin" 

mkdir -p $OUTDIR

## ---- Times

# When sourced from mtg.sh, use the same image time as specMAGIC (ymd, hh, mm).
# Run on its own, fall back to the test date.
if [[ -n "${ymd:-}" ]]; then
    year=${ymd:0:4}
    month=${ymd:4:2}
    day=${ymd:6:2}
    hours=$hh
    minutes=$mm
else
    year=2026
    month=05
    day=20
    hours=12    # or put a list here
    minutes=00  # or put a list here
fi

echo "Clear-sky archive: days before ${year}-${month}-${day}, ${hours}:${minutes} UTC"

for hour in $hours
do

    for minute in $minutes
    do

        echo "Hello elloise!!"

        rm -f file-list.txt
        date=$hour$minute

        for lday in 1 2 3 4 5 #6 7 8 9 10 11 12 13 14 15 16 17 18
        do
            timestamp=$(date -d "${year}-${month}-${day} ${lday} day ago" +%Y%m%d)${hour}${minute}

	        filename="mtg_fci_fdss_1km-vis_06-"$timestamp"00-"*"00.nc"
            # warn rather than fail on a missing day (mtg.sh runs with set -e)
            match=$(compgen -G "$SATDIR/$filename" || true)
            if [[ -z "$match" ]]; then
                echo "Warning: no clear-sky archive image for $timestamp" >&2
            else
                echo "$match" >> file-list.txt
            fi

        done

        if [[ ! -s file-list.txt ]]; then
            echo "Error: no clear-sky archive images found in $SATDIR before ${year}-${month}-${day} ${hour}:${minute}" >&2
            return 1 2>/dev/null || exit 1
        fi

    done

done


export HOME="$HOME"
export RMIN_OUT="$OUTDIR"
export RMIN_FILE_LIST="$HOME/file-list.txt" 
export CLEARSKY_ON=1 

# We assume c++ code is already compiled!! 

echo "Done!"
