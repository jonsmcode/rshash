#!/bin/bash
# small builds that used to crash or to miss hits: levels without any or without frequent minimisers, sequences shorter
# than k, thresholds above 255. every query is a substring of the text, so all k-mers/shapes have to be found, and
# lookup and locate have to agree.
# usage: test_edge_cases.sh [rshash binary]
B=$(realpath "${1:-$(dirname "$0")/../build/source/rshash}")
D=$(mktemp -d); trap 'rm -rf "$D"' EXIT; cd "$D" || exit 1
awk 'BEGIN { srand(3); split("A C G T", b, " ")
  split("20000 10 25 3000", n, " ")
  for(i = 1; i <= 4; i++) { s = ""; for(j = 0; j < n[i]; j++) s = s b[int(4*rand())+1]; if(i == 1) first = s
    printf ">s%d\n%s\n", i, s > "unique.fa" }
  r = substr(first, 1, 400); s = ""; for(i = 0; i < 200; i++) s = s r substr(first, 401 + 20*i, 20)
  printf ">r\n%s\n", s > "repeat.fa"
  for(i = 0; i < 38; i++) printf "@r\n%s\n+\n%s\n", substr(first, 500*i+1, 100), sprintf("%100s", "") > "unique.fq"
  for(i = 0; i < 38; i++) printf "@r\n%s\n+\n%s\n", substr(s, 420*i+7, 100), sprintf("%100s", "") > "repeat.fq" }'
sed -i 's/ /I/g' unique.fq repeat.fq
passed=0; failed=0
for f in unique repeat; do for shape in "-k 31" "--shape 549754826455" "--shape 549754826455 --ht" "--shape 549754826455 --shape 549754925919"; do
for level in 1 2 3; do for t in 64 256; do
  a="$shape --level $level --m1 13 --m2 15 --m3 17 --t1 $t --t2 $t --t3 $t"
  ok=1; found=()
  for loc in "" --loc; do
    mode=lookup; [ -n "$loc" ] && mode=locate
    timeout 60 "$B" build -i $f.fa -d x.idx $a $loc > build.log 2>&1 || ok=0
    found+=("$(timeout 60 "$B" $mode -d x.idx -q $f.fq 2>&1 | sed -n 's/^num_positive_kmers = //p')")
    [[ ${found[-1]} = *"(100%)" ]] || ok=0
    rm -f x.idx
  done
  [[ ${found[0]} = "${found[1]}" ]] || ok=0
  if [ $ok = 1 ]; then passed=$((passed+1)); else failed=$((failed+1)); echo "FAILED: $f $a: ${found[*]}"; fi
done; done; done; done
echo "$passed/$((passed+failed)) edge cases passed"; [ $failed = 0 ]
