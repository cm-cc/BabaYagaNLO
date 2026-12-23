#!/bin/bash
# Versione parallela del test di installazione di BabaYaga.
# Ogni combinazione di parametri gira in una cartella propria (runs/NNNN_.../),
# con al massimo NPROC job contemporanei (default: tutte le CPU).
#   uso:  ./check_parallel.sh            # usa $(nproc) CPU
#         NPROC=8 ./check_parallel.sh    # limita a 8 job

REF_FILE="reference.txt"
BABAYAGA="$(pwd)/babayaga"
RUNDIR="runs"
NPROC="${NPROC:-$(nproc)}"

if [ ! -f "$REF_FILE" ]; then
    echo -e "\033[31m[ERROR] Reference file '$REF_FILE' not found!\033[0m"
    echo "Please create '$REF_FILE' or update the REF_FILE variable in the script."
    exit 1
fi
if [ ! -x "$BABAYAGA" ]; then
    echo -e "\033[31m[ERROR] Executable '$BABAYAGA' not found!\033[0m"
    exit 1
fi

fs_list=("ee" "mm" "gg" "pp" "mr" "pr" "er")

# Test per 'er' (Bhabha radiativo) con i tagli BES3 messi nella card
#   sqrt(s) = 4 GeV, |cos th+-| <= 0.93, |cos th_g| <= 0.92, E_g > 0.4 GeV
er_ord_list=("a_rad" "exprad")
er_chtag_list=(1 2 3)
er_nev=100000
er_seed=1289

rm -rf "$RUNDIR"
mkdir -p "$RUNDIR"

# ---------------------------------------------------------------------------
# Esegue UN job: scrive la card, lancia babayaga, confronta col riferimento.
# Il risultato va in $dir/result; se fallisce crea anche $dir/FAIL.
# ---------------------------------------------------------------------------
run_job() {
    local dir=$1 fs=$2 ord=$3 arun=$4 chtag=$5 iffpi=$6 phidec=$7 zmax=$8 extra_cuts=$9
    local path="$dir/out/"
    mkdir -p "$path"

    if [ "$fs" == "er" ]; then
        cat > "$dir/input" <<EOF
fs $fs
nev $er_nev
path $path
ord $ord
model matched
mode weighted
arun $arun
eps 1.d-4
chtag $chtag
ecms 4
thmin 21.56518502
thmax 158.4348150
thgmin 23.07391807
thgmax 156.9260819
egmin 0.4
emin 0
zmax 180
nphot -1
saveevents no
seed $er_seed
run
EOF
    else
        cat > "$dir/input" <<EOF
fs $fs
nev 1000
path $path
ord $ord
ecms 1.02
zmax $zmax
thmin 20
thmax 160
model matched
mode weighted
arun $arun
nphot -1
iffpi $iffpi
iFSRdisp 1
phidec $phidec
eps 1d-5
compttens 0
what_ffpi bwsum2
seed 55
$extra_cuts
run
EOF
    fi

    "$BABAYAGA" < "$dir/input" > "$dir/log" 2>&1

    local label
    if [ "$fs" == "er" ]; then
        label="fs: $fs | arun: $arun | iffpi: $iffpi | ord: $ord | chtag: $chtag | phidec: $phidec"
    else
        label="fs: $fs | arun: $arun | iffpi: $iffpi | ord: $ord | phidec: $phidec"
    fi

    if ! ls "$path"stat* 1> /dev/null 2>&1; then
        echo "$label | [Error: ${path}stat* not found, see $dir/log]" > "$dir/result"
        touch "$dir/FAIL"
        return
    fi

    local res ref_line ref_res is_ok status
    res=$(grep -h "total:" "$path"stat* | awk '{print $2, $4}')

    ref_line=$(grep "fs: $fs " "$REF_FILE" | grep "arun: $arun " | grep "iffpi: $iffpi " | grep "ord: $ord ")
    if [ "$fs" == "er" ]; then
        ref_line=$(echo "$ref_line" | grep "chtag: $chtag ")
    fi
    if echo "$ref_line" | grep -q "phidec: $phidec"; then
        ref_line=$(echo "$ref_line" | grep "phidec: $phidec ")
    fi

    if [ -n "$ref_line" ]; then
        ref_res=$(echo "$ref_line" | awk '{print $(NF-1), $NF}')
        is_ok=$(awk -v r1="$res" -v r2="$ref_res" '
        BEGIN {
            n1 = split(r1, a)
            n2 = split(r2, b)
            if (n1 != n2 || n1 == 0) { print 0; exit }
            tol = 1e-5
            for (i = 1; i <= 1; i++) {
                diff = (a[i] - b[i])/(a[i])
                if (diff < 0) diff = -diff
                if (diff >= tol) { print 0; exit }
            }
            print 1
        }')
        if [ "$is_ok" -eq 1 ]; then
            status="\033[32m[OK]\033[0m"
        else
            status="\033[31m[MISMATCH! Expected: $ref_res]\033[0m"
            touch "$dir/FAIL"
        fi
    else
        status="\033[33m[REFERENCE NOT FOUND]\033[0m"
        touch "$dir/FAIL"
    fi
    echo -e "$label | xsec: $res | $status" | tee "$dir/result"
#    echo -e "$label | xsec: $res | $status" > "$dir/result"
}

# ---------------------------------------------------------------------------
# Loop sulle combinazioni: invece di eseguire subito, lancia in background
# e aspetta quando ci sono già NPROC job attivi.
# ---------------------------------------------------------------------------
echo "Running jobs on $NPROC CPU(s)..."
idx=0
for fs in "${fs_list[@]}"; do
    if [ "$fs" == "er" ]; then
        ord_list=("${er_ord_list[@]}")
        chtag_list=("${er_chtag_list[@]}")
    else
        ord_list=("born" "alpha" "exp")
        chtag_list=(0)   # 0 = chtag non usato
    fi
    for ord in "${ord_list[@]}"; do

        if [ "$fs" == "mr" ] || [ "$fs" == "pr" ]; then
            zmax=180
            extra_cuts="egmin 0.02"
        else
            zmax=10
            emin_val=$(awk 'BEGIN {print 0.4 * 1.02}')
            extra_cuts="emin $emin_val"
        fi

        if [ "$fs" == "pp" ] || [ "$fs" == "pr" ]; then
            arun_list=("off")
            iffpi_list=(1 2 3)
        else
            arun_list=("off" "nsk")
            iffpi_list=(0)
        fi

        for arun in "${arun_list[@]}"; do
          for chtag in "${chtag_list[@]}"; do
            for iffpi in "${iffpi_list[@]}"; do

                if [ "$iffpi" -eq 1 ] && [ "$fs" == "pr" ] && [ "$ord" == "exp" ]; then
                    phidec_list=("000" "100" "030" "001" "131")
                else
                    phidec_list=("000")
                fi

                for phidec in "${phidec_list[@]}"; do
                    dir=$(printf "%s/%04d_%s_%s_%s_c%s_i%s_p%s" "$RUNDIR" "$idx" "$fs" "$ord" "$arun" "$chtag" "$iffpi" "$phidec")
                    mkdir -p "$dir"

                    # attende che si liberi una CPU
                    while (( $(jobs -rp | wc -l) >= NPROC )); do
                        wait -n
                    done

                    run_job "$dir" "$fs" "$ord" "$arun" "$chtag" "$iffpi" "$phidec" "$zmax" "$extra_cuts" &
                    idx=$((idx + 1))
                done
            done
          done
        done
    done
done

wait   # aspetta la fine di tutti i job

# ---------------------------------------------------------------------------
# Risultati in ordine (le cartelle sono numerate) e verifica finale
# ---------------------------------------------------------------------------
for d in "$RUNDIR"/*/; do
    [ -f "$d/result" ] || { echo "$d | [Error: no result]"; touch "$d/FAIL"; }
done
mismatch_count=$(find "$RUNDIR" -name FAIL | wc -l)

echo "--------------------------------------------------------------------------------"
echo "Total jobs: $idx"
if [ "$mismatch_count" -eq 0 ]; then
    echo -e "\033[32m\033[1mCHECK OK, CORRECT INSTALLATION\033[0m"
else
    echo -e "\033[31m\033[1m[CHECK FAILED] Found $mismatch_count mismatch(es) or error(s) during execution.\033[0m"
fi
echo "--------------------------------------------------------------------------------"
