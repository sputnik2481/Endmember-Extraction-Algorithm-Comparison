hcube = imhypercube("PaviaU.hdr")

numEndmembers = countEndmembersHFC(hcube,PFA=10^-7);

datacube = gather(hcube);
endmembers_ppi = ppi(datacube,numEndmembers);

figure
plot(endmembers_ppi)
xlabel("Band Number")
ylabel("Pixel Values")
title({"Endmembers Spectra","Number of Endmembers = "+num2str(numEndmembers)});
ylim([0 9000])

figure
datacube = gather(hcube)
abundanceMap = estimateAbundanceLS(datacube,endmembers_ppi,Method="fcls");
montage(abundanceMap(:,:,1:numEndmembers),Size=[1 numEndmembers],BorderSize=[20 20])
colormap default
colorbar
title("PPI Em 1 | Em 2 | Em 3 | Em 4 | Em 5 | Em 6 | Em 7 | Em 8 ",FontSize=14)

datacube = gather(hcube);
score = zeros(size(datacube,1),size(datacube,2),numEndmembers);
for i = 1:numEndmembers
    score(:,:,i) = sam(hcube,endmembers_ppi(:,i));
end

[~,matchingIndx] = min(score,[],3);

rgbImg = colorize(hcube,Method="rgb");
figure(Position=[0 0 1100 500])
subplot(Position=[0 0.15 0.4 0.8])
imagesc(rgbImg)
axis off
title("RGB Image of Hyperspectral Data")
subplot(Position=[0.45 0.15 0.4 0.8])
imagesc(matchingIndx)
axis off
title("Indices of Matching Endmembers")
colorbar

score = zeros(1,numEndmembers-1);
refSpectrum = endmembers_ppi(:,numEndmembers);

for i = 2:numEndmembers
    testSpectrum = endmembers_ppi(:,i);
    score(i-1) = sam(testSpectrum,refSpectrum);
end

[minval,minidx] = min(score);
maxMatch = endmembers_ppi(:,minidx);
[maxval,maxidx] = max(score);
minMatch = endmembers_ppi(:,maxidx);

figure
plot(refSpectrum)
hold on
plot(maxMatch,"k")
plot(minMatch,"r")
xlabel("Band Number")
ylabel("Data Values")
legend("Reference spectrum","Minimum match test spectrum","Maximum match test spectrum", ...
    Location="southoutside")
title("Similarity Between Spectra")
annotation("textarrow",[0.25 0.25],[0.4 0.5],String="Max score: "+maxval)
annotation("textarrow",[0.6 0.55],[0.6 0.45],String="Min score: "+minval)