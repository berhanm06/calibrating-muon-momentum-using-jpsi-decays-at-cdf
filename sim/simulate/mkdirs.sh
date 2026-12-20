for i in {2..20}
do
a=$((i-1))
rm -Rf job_$i
mkdir job_$i
cd job_$i
cp ../../simulation/*.C .
sed -i "s/_1/_$i/g" runpsiv7.C
cp ../submit.sh .
sed -i "s/_1/_$i/g" submit.sh
cp ../batch.submit .
sed -i "s/submit_1/submit_$i/g" batch.submit
cp ../../simulation/*.cc .
cp ../../simulation/*.txt .
cp ../../simulation/*.hh .
cp ../../simulation/*.h .
cp ../../simulation/*.root .
echo Loop $i done
cd ../
done
