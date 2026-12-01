#!/bin/bash

##############################################################################
# HADDOCK3 DOCKING AUTOMATION PIPELINE
##############################################################################

set -e

##############################################################################
# DEPENDENCY CHECK
##############################################################################

for cmd in wget haddock3 awk grep sort cut tee; do
    if ! command -v $cmd >/dev/null 2>&1; then
        echo "ERROR: $cmd is not found in PATH."
        exit 1
    fi
done

##############################################################################
# FUNCTIONS
##############################################################################

download_pdb() {

    local pdb

    pdb=$(echo "$1" | tr '[:lower:]' '[:upper:]')

    echo
    echo "Downloading ${pdb}..."

    wget -q \
        -O "${pdb}.pdb" \
        "https://files.rcsb.org/download/${pdb}.pdb"

    if [ ! -s "${pdb}.pdb" ]; then
        echo "ERROR: Could not download ${pdb}"
        exit 1
    fi

    echo "Download successful."
}

##############################################################################

extract_chain() {

    local INPUT=$1
    local CHAIN=$2
    local OUTPUT=$3

    awk -v ch="$CHAIN" '
    /^ATOM|^HETATM/{
        if(substr($0,22,1)==ch)
            print
    }
    END{
        print "END"
    }' "$INPUT" > "$OUTPUT"
}

##############################################################################

rename_chain() {

    local INPUT=$1
    local NEWCHAIN=$2
    local OUTPUT=$3

    awk -v chain="$NEWCHAIN" '
    /^ATOM|^HETATM/{
        $0=substr($0,1,21) chain substr($0,23)
        print
        next
    }
    {print}
    ' "$INPUT" > "$OUTPUT"
}

##############################################################################

validate_decimal() {

    if ! [[ "$1" =~ ^[0-9]+(\.[0-9])?$ ]]; then
        echo
        echo "ERROR:"
        echo "Numeric value must contain at most one decimal place."
        exit 1
    fi
}

##############################################################################

check_residue() {

    local FILE=$1
    local CHAIN=$2
    local RESID=$3

    awk \
    -v ch="$CHAIN" \
    -v rs="$RESID" '
    /^ATOM/{
        chain=substr($0,22,1)
        resid=int(substr($0,23,4))

        if(chain==ch && resid==rs)
            found=1
    }

    END{
        exit(!found)
    }' "$FILE"

    if [ $? -ne 0 ]; then

        echo
        echo "ERROR:"
        echo "Residue ${RESID} not found in chain ${CHAIN}"
        exit 1

    fi
}

##############################################################################

check_atom() {

    local FILE=$1
    local CHAIN=$2
    local RESID=$3
    local ATOM=$4

    awk \
    -v ch="$CHAIN" \
    -v rs="$RESID" \
    -v atm="$ATOM" '
    /^ATOM/{

        chain=substr($0,22,1)
        resid=int(substr($0,23,4))
        atom=$3

        if(chain==ch && resid==rs && atom==atm)
            found=1
    }

    END{
        exit(!found)
    }' "$FILE"

    if [ $? -ne 0 ]; then

        echo
        echo "ERROR:"
        echo "Atom ${ATOM} not found in residue ${RESID} chain ${CHAIN}"
        exit 1

    fi
}

##############################################################################
# BANNER
##############################################################################

clear

echo "=============================================================="
echo "                  HADDOCK3 DOCKING PIPELINE"
echo "=============================================================="
echo

##############################################################################
# PROJECT
##############################################################################

read -p "Project name: " PROJECT

PROJECT_DIR="dock_${PROJECT}"

mkdir -p "$PROJECT_DIR"

cd "$PROJECT_DIR"

mkdir -p pdb
mkdir -p restraints
mkdir -p config
mkdir -p logs

##############################################################################
# DOCKING TYPE
##############################################################################

echo
echo "Docking Mode"
echo "1 - Homodimer"
echo "2 - Heterodimer"
echo

read -p "Selection: " MODE

##############################################################################
# HOMODIMER
##############################################################################

if [ "$MODE" = "1" ]; then

    read -p "PDB code: " PDB1

    download_pdb "$PDB1"

    mv "${PDB1^^}.pdb" pdb/

    echo
    echo "Available chains:"
    grep '^ATOM' pdb/${PDB1^^}.pdb \
    | cut -c22 \
    | sort -u

    echo
    read -p "Choose chain to duplicate: " CHAIN

    extract_chain \
        "pdb/${PDB1^^}.pdb" \
        "$CHAIN" \
        "pdb/tmp_chain.pdb"

    rename_chain \
        "pdb/tmp_chain.pdb" \
        "A" \
        "pdb/${PDB1^^}_A.pdb"

    rename_chain \
        "pdb/tmp_chain.pdb" \
        "B" \
        "pdb/${PDB1^^}_B.pdb"

    rm pdb/tmp_chain.pdb

    MOL1="${PDB1^^}_A.pdb"
    MOL2="${PDB1^^}_B.pdb"

##############################################################################
# HETERODIMER
##############################################################################

elif [ "$MODE" = "2" ]; then

    read -p "Receptor PDB code: " PDB1
    read -p "Ligand PDB code: " PDB2

    download_pdb "$PDB1"
    download_pdb "$PDB2"

    mv "${PDB1^^}.pdb" pdb/
    mv "${PDB2^^}.pdb" pdb/

    MOL1="${PDB1^^}.pdb"
    MOL2="${PDB2^^}.pdb"

else

    echo "Invalid option."
    exit 1

fi

##############################################################################
# RESTRAINT FILE
##############################################################################

echo
echo "=============================================================="
echo "RESTRAINT DEFINITION"
echo "=============================================================="
echo

read -p "Restraint filename (without extension): " TBLNAME

TBLFILE="restraints/${TBLNAME}.tbl"

> "$TBLFILE"

read -p "Number of restraints: " NREST

for ((i=1;i<=NREST;i++))
do

    echo
    echo "Restraint $i"

    read -p "Molecule A chain: " CHAINA
    read -p "Molecule A residue: " RESA
    read -p "Molecule A atom: " ATOMA

    read -p "Molecule B chain: " CHAINB
    read -p "Molecule B residue: " RESB
    read -p "Molecule B atom: " ATOMB

    check_residue "pdb/${MOL1}" "$CHAINA" "$RESA"
    check_residue "pdb/${MOL2}" "$CHAINB" "$RESB"

    check_atom "pdb/${MOL1}" "$CHAINA" "$RESA" "$ATOMA"
    check_atom "pdb/${MOL2}" "$CHAINB" "$RESB" "$ATOMB"

    read -p "Target distance: " DIST
    read -p "Lower bound: " LOWER
    read -p "Upper bound: " UPPER

    validate_decimal "$DIST"
    validate_decimal "$LOWER"
    validate_decimal "$UPPER"

cat >> "$TBLFILE" << EOF
assign (segid ${CHAINA} and resid ${RESA} and name ${ATOMA})
       (segid ${CHAINB} and resid ${RESB} and name ${ATOMB})
       ${DIST} ${LOWER} ${UPPER}

EOF

done

##############################################################################
# RUN CONFIGURATION
##############################################################################

echo
read -p "Run name: " RUNNAME

RUN_DIR="run_${RUNNAME}"

cat > config/run.cfg << EOF
run_dir = "../${RUN_DIR}"

molecules = [
"../pdb/${MOL1}",
"../pdb/${MOL2}"
]

[topoaa]

[rigidbody]
ambig_fname = "../${TBLFILE}"

[caprieval]
EOF

##############################################################################
# FINAL VALIDATION
##############################################################################

CHAINS1=$(grep '^ATOM' pdb/${MOL1} | cut -c22 | sort -u | tr -d '\n')
CHAINS2=$(grep '^ATOM' pdb/${MOL2} | cut -c22 | sort -u | tr -d '\n')

if [ "$CHAINS1" = "$CHAINS2" ]; then

    echo
    echo "ERROR:"
    echo "Non-unique chain identifiers detected."
    echo "HADDOCK requires unique chain IDs."
    exit 1

fi

##############################################################################
# SUMMARY
##############################################################################

echo
echo "=============================================================="
echo "SUMMARY"
echo "=============================================================="
echo "Project        : $PROJECT_DIR"
echo "Molecule 1     : $MOL1"
echo "Molecule 2     : $MOL2"
echo "Restraints     : $NREST"
echo "TBL file       : ${TBLNAME}.tbl"
echo "Run directory  : $RUN_DIR"
echo "=============================================================="

##############################################################################
# RUN HADDOCK
##############################################################################

echo
echo "Starting HADDOCK3..."
echo

cd config

haddock3 run.cfg 2>&1 | tee ../logs/haddock.log

echo
echo "=============================================================="
echo "COMPLETED"
echo "=============================================================="
echo "Results directory:"
echo "../${RUN_DIR}"
echo
echo "Log file:"
echo "../logs/haddock.log"
echo "=============================================================="
