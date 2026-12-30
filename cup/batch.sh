# batch.sh folder [at-once]: runs every line of out/folder/jobs, each as  name key=value ...
# The runs write name.png, name.raw, name+00.raw ... and name.txt beside the job list.
cd "$(dirname "$0")/out/$1" || exit 1
J=${2:-4}; CUP=../../cup; [ -x $CUP.exe ] && CUP=$CUP.exe
while read -r n a || [ -n "$n" ]; do
    [ -z "$n" ] && continue
    while [ $(jobs -rp | wc -l) -ge $J ]; do wait -n; done
    $CUP run every=1 noise=2e-4 seconds=16 box=0.0601 $a png=$n > $n.txt 2>&1 &
done < "${3:-jobs}"
wait
