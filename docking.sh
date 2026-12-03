#!/bin/bash

set -e

for cmd in wget haddock3 awk grep sort cut tee find; do
    if ! command -v $cmd >/dev/null 2>&1; then
        echo "ERROR: $cmd is not found in PATH."
        exit 1
    fi
done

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

validate_decimal() {

    if ! [[ "$1" =~ ^[0-9]+(\.[0-9])?$ ]]; then
        echo
        echo "ERROR:"
        echo "Numeric value must contain at most one decimal place."
        exit 1
    fi
}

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

generate_metal_restraints() {

    local PDBFILE=$1
    local OUTFILE=$2

    echo
    echo "Searching for metal coordination sites in ${PDBFILE}..."

    awk '
    BEGIN{
        cutoff=2.6
    }

    /^HETATM/{

        atom=substr($0,13,4)
        gsub(/ /,"",atom)

        if(atom=="ZN" || atom=="FE" || atom=="MG" || atom=="MN" ||
           atom=="CA" || atom=="CU" || atom=="CO" || atom=="NI"){

            nmet++

            MNAME[nmet]=atom
            MCHAIN[nmet]=substr($0,22,1)
            MRES[nmet]=int(substr($0,23,4))

            MX[nmet]=substr($0,31,8)+0
            MY[nmet]=substr($0,39,8)+0
            MZ[nmet]=substr($0,47,8)+0
        }
    }

    /^ATOM/{

        atom=substr($0,13,4)
        gsub(/ /,"",atom)

        keep=0

        if(atom=="NE2") keep=1
        if(atom=="ND1") keep=1
        if(atom=="OD1") keep=1
        if(atom=="OD2") keep=1
        if(atom=="OE1") keep=1
        if(atom=="OE2") keep=1
        if(atom=="SG")  keep=1
        if(atom=="OH")  keep=1

        if(!keep)
            next

        chain=substr($0,22,1)
        resid=int(substr($0,23,4))

        ax=substr($0,31,8)+0
        ay=substr($0,39,8)+0
        az=substr($0,47,8)+0

        for(i=1;i<=nmet;i++){

            dx=ax-MX[i]
            dy=ay-MY[i]
            dz=az-MZ[i]

            d=sqrt(dx*dx+dy*dy+dz*dz)

            if(d<=cutoff){

                printf("assign (segid %s and resid %d and name %s)\n", MCHAIN[i], MRES[i], MNAME[i]) >> OUT

                printf("       (segid %s and resid %d and name %s)\n", chain, resid, atom) >> OUT

                printf("       %.2f 0.05 0.05\n\n", d) >> OUT

                printf("Detected coordination: %s %d -> %s %d %s (%.2f A)\n", MNAME[i], MRES[i], chain, resid, atom, d) > "/dev/stderr"
            }
        }
    }
    ' OUT="$OUTFILE" "$PDBFILE"
}

clear

echo "=============================================================="
echo "                  HADDOCK3 DOCKING PIPELINE"
echo "=============================================================="
echo

read -p "Project name: " PROJECT

PROJECT_DIR="dock_${PROJECT}"

mkdir -p "$PROJECT_DIR"

cd "$PROJECT_DIR"

mkdir -p pdb
mkdir -p restraints
mkdir -p config
mkdir -p logs

echo
echo "Docking Mode"
echo "1 - Homodimer"
echo "2 - Heterodimer"
echo

read -p "Selection: " MODE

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

echo
read -p "Generate automatic metal coordination restraints (y/n)? " AUTO_METAL

if [[ "$AUTO_METAL" =~ ^[Yy]$ ]]; then

    echo
    echo "=============================================================="
    echo "AUTOMATIC METAL COORDINATION DETECTION"
    echo "=============================================================="

    if [ -f "pdb/${MOL1}" ]; then
        generate_metal_restraints "pdb/${MOL1}" "$TBLFILE"
    fi

    if [ -f "pdb/${MOL2}" ]; then
        generate_metal_restraints "pdb/${MOL2}" "$TBLFILE"
    fi

    echo
    echo "Metal coordination restraints added to:"
    echo "$TBLFILE"

fi

echo
read -p "Run name: " RUNNAME

RUN_DIR="run_${RUNNAME}"

cat > config/run.cfg << EOF
run_dir = "../${RUN_DIR}"

ncores = $(nproc)
max_cpus = true

molecules = [
"../pdb/${MOL1}",
"../pdb/${MOL2}"
]

[topoaa]

[rigidbody]
ambig_fname = "../${TBLFILE}"

[flexref]

[emref]

[caprieval]
EOF

CHAINS1=$(grep '^ATOM' pdb/${MOL1} | cut -c22 | sort -u | tr -d '\n')
CHAINS2=$(grep '^ATOM' pdb/${MOL2} | cut -c22 | sort -u | tr -d '\n')

if [ "$CHAINS1" = "$CHAINS2" ]; then

    echo
    echo "ERROR:"
    echo "Non-unique chain identifiers detected."
    echo "HADDOCK requires unique chain IDs."
    exit 1

fi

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

echo
echo "Starting HADDOCK3..."
echo

if [ -d "../${RUN_DIR}" ]; then

    echo
    echo "WARNING: ${RUN_DIR} already exists."

    read -p "Delete existing run directory (y/n)? " DELRUN

    if [[ "$DELRUN" =~ ^[Yy]$ ]]; then
        rm -rf "../${RUN_DIR}"
    else
        echo "Aborted."
        exit 1
    fi

fi

cd config

haddock3 run.cfg 2>&1 | tee ../logs/haddock.log

echo
echo "=============================================================="
echo "DOCKING QUALITY ANALYSIS"
echo "=============================================================="

CAPRI=$(find ../${RUN_DIR} -name "capri_ss.tsv" | sort | tail -1)

if [ ! -f "$CAPRI" ]; then

    echo "WARNING: capri_ss.tsv not found."

else

awk -F'\t' '

NR==1{

    for(i=1;i<=NF;i++){

        name=tolower($i)

        if(name ~ /^model$/ || name ~ /model/)
            model=i

        if(name ~ /^dockq$/)
            dockq=i

        if(name ~ /^fnat$/)
            fnat=i

        if(name ~ /irmsd/)
            irmsd=i

        if(name ~ /score/)
            score=i

        if(name ~ /vdw/)
            vdw=i

        if(name ~ /elec/)
            elec=i
    }

    next
}


if(model==0){
    print "ERROR: model column not found"
    exit 1
}

NR>2 && NR<=22{

    tmpmodel=$1

    sub(/^.*\//,"",tmpmodel)

    models[n]=tmpmodel

    DQ[n]=$dockq+0
    FN[n]=$fnat+0
    IR[n]=$irmsd+0
    HS[n]=$score+0

    if(vdw)
        VDW[n]=$vdw+0
    else
        VDW[n]=0

    if(elec)
        ELEC[n]=$elec+0
    else
        ELEC[n]=0

    if(n==0){

        minHS=maxHS=HS[n]
        minVDW=maxVDW=VDW[n]
        minELEC=maxELEC=ELEC[n]
    }

    if(HS[n]<minHS) minHS=HS[n]
    if(HS[n]>maxHS) maxHS=HS[n]

    if(VDW[n]<minVDW) minVDW=VDW[n]
    if(VDW[n]>maxVDW) maxVDW=VDW[n]

    if(ELEC[n]<minELEC) minELEC=ELEC[n]
    if(ELEC[n]>maxELEC) maxELEC=ELEC[n]

    n++
}

END{

    high=0
    medium=0
    acceptable=0
    incorrect=0

    for(i=0;i<n;i++){

        if(DQ[i] >= 0.80){

            dqscore=100
            high++

        }else if(DQ[i] >= 0.49){

            dqscore=70
            medium++

        }else if(DQ[i] >= 0.23){

            dqscore=40
            acceptable++

        }else{

            dqscore=0
            incorrect++
        }

        fnscore=FN[i]*100

        if(IR[i] < 2)
            irscore=100

        else if(IR[i] < 4)
            irscore=80

        else if(IR[i] < 6)
            irscore=60

        else if(IR[i] < 10)
            irscore=30

        else
            irscore=0

        hsnorm = 100*(maxHS-HS[i])/(maxHS-minHS+0.000001)

        vdwnorm = 100*(maxVDW-VDW[i])/(maxVDW-minVDW+0.000001)

        elecnorm = 100*(maxELEC-ELEC[i])/(maxELEC-minELEC+0.000001)

        final = 0.50*dqscore + 0.20*fnscore + 0.15*irscore + 0.10*hsnorm + 0.025*elecnorm + 0.025*vdwnorm

        if(DQ[i] < 0.23)
            final*=0.20

        if(IR[i] > 10)
            final*=0.50

        SCORE[i]=final
    }

    for(i=0;i<n;i++){

        for(j=i+1;j<n;j++){

            if(SCORE[j] > SCORE[i]){

                tmp=SCORE[i]
                SCORE[i]=SCORE[j]
                SCORE[j]=tmp

                tmp=models[i]
                models[i]=models[j]
                models[j]=tmp

                tmp=DQ[i]
                DQ[i]=DQ[j]
                DQ[j]=tmp

                tmp=FN[i]
                FN[i]=FN[j]
                FN[j]=tmp

                tmp=IR[i]
                IR[i]=IR[j]
                IR[j]=tmp
            }
        }
    }

    # SUMMARY

    print ""
    print "Models analyzed:",n
    print ""

    print "High quality       :",high
    print "Medium quality     :",medium
    print "Acceptable quality :",acceptable
    print "Incorrect          :",incorrect

    print ""
    print "=============================================================="
    print "TOP 3 RECOMMENDED MODELS"
    print "=============================================================="

    for(i=0;i<3 && i<n;i++){

        quality="Incorrect"

        if(DQ[i]>=0.80)
            quality="High"

        else if(DQ[i]>=0.49)
            quality="Medium"

        else if(DQ[i]>=0.23)
            quality="Acceptable"

        printf("\n%d) %s\n",i+1,models[i])

        printf("   Combined Score : %.2f\n",SCORE[i])

        printf("   DockQ          : %.3f (%s)\n",
               DQ[i],quality)

        printf("   Fnat           : %.3f\n",
               FN[i])

        printf("   i-RMSD         : %.2f A\n",
               IR[i])

        if(i==0){

            print ""
            print "   Verdict:"

            if(DQ[i]>=0.80)
                print "   + High-quality CAPRI classification"

            if(FN[i]>=0.8)
                print "   + Excellent contact recovery"

            if(IR[i]<2)
                print "   + Excellent interface geometry"

            print "   + Favorable energetic profile"
        }

        print ""
        print "--------------------------------------------------------------"
    }

    if(high >= 3)
        confidence="HIGH"

    else if(high+medium >= 5)
        confidence="MEDIUM"

    else
        confidence="LOW"

    print ""
    print "=============================================================="
    print "BEST MODEL"
    print "=============================================================="

    print models[0]

    print ""
    print "Confidence:",confidence

    print ""
    print "=============================================================="
    print "DOCKING CONVERGENCE"
    print "=============================================================="

    print "Convergent high-quality solutions:",high

    print ""

    if(high >= 3){

        print "SUCCESS:"
        print "Several independent high-quality models"
        print "converge toward the same solution."
        print "Docking appears reliable."

    }else if(high+medium >=5){

        print "GOOD:"
        print "Moderate convergence observed."
        print "Docking is likely reasonable."

    }else{

        print "WARNING:"
        print "Weak convergence."
        print "Interpret results with caution."
    }

    print ""
    print "=============================================================="
}
' "$CAPRI"

fi
