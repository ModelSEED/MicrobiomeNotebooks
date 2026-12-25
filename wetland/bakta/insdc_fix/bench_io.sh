#!/usr/bin/env bash
# Benchmark + check of the patched GenBank/EMBL step on a finished giant: re-export SRR14699985_reasm1to2kb from its stored JSON with the patched
# Bakta (bakta_io), time each step, compare with the stored files. Unpatched, this step took 12-19 3:46 AM to 12-22 7:10 AM CST.
a=$1; O=/scratch1/afreiburger/wetland_bakta_asm/fastio; B=/scratch1/afreiburger/wetland_bakta_asm; E=/scratch1/afreiburger/tools/bakta_1.11.4
mkdir -p $O/bench && cd $O/bench && rm -rf io_$a; export PYTHONPATH=$O PATH=$E/bin:$PATH
/usr/bin/time -v nice -n 10 $E/bin/python3.11 $E/bin/bakta_io --output io_$a --prefix $a $B/runs/$a/$a.json > io_$a.out 2> io_$a.time; echo "rc=$? $(date)" >> io_$a.out
for x in gbff embl gff3 tsv faa ffn; do n=$(cmp -s <(sed -E "s/[0-9]{2}-[A-Z]{3}-20[0-9]{2}//; s#[0-9]{2}/[0-9]{2}/20[0-9]{2}, [0-9:]{8}##" $B/runs/$a/$a.$x) <(sed -E "s/[0-9]{2}-[A-Z]{3}-20[0-9]{2}//; s#[0-9]{2}/[0-9]{2}/20[0-9]{2}, [0-9:]{8}##" io_$a/$a.$x) && echo identical || echo DIFFERS); echo "$x $n"; done > io_$a.cmp; echo done >> io_$a.cmp
