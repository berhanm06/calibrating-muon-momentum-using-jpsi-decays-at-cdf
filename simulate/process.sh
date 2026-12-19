
#root -q -b hadd.C
hadd -j 8 -ff psi_mc.root psi_1.root psi_2.root psi_3.root psi_4.root psi_5.root psi_6.root psi_7.root psi_8.root psi_9.root psi_10.root psi_11.root psi_12.root psi_13.root psi_14.root psi_15.root psi_16.root psi_17.root psi_18.root psi_19.root psi_20.root

cd ../plots
root -q -b psi_res.C

cd ../fits
root -q -b psi_time_fits.cpp >& fits.log
root -q -b psi_runmodel_fit.cpp >& run.log 
root -q -b psi_curvmodel_fit.cpp >& curv.log 
root -q -b psi_cotmodel_fit.cpp >& cot.log 
root -q -b psi_corrmodel_fit.cpp >& corr.log 
root -q -b psi_tiltmodel_fit.cpp >& tilt.log 
./split2.sh

cd ../note
pdflatex newsim

