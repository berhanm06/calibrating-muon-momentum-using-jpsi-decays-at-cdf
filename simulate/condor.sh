for i in {2..20}
do
a=$((i-1))
cd job_$i
condor_submit batch.submit
cd ../
done
