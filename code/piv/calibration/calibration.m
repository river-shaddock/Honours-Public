I = imread("/Volumes/sammy/river/piv/pivc/PIVC4x/images/frame00005.jpg");

[imagePoints, boardSize] = detectCheckerboardPoints(I,MinCornerMetric=0.15);

% reorder image points
imagePoints = imagePoints(end:-1:1,:);


valid = all(~isnan(imagePoints),2);
validPoints = imagePoints(valid,:);

worldPoints = generateCheckerboardPoints(boardSize,10);
tform = fitgeotform2d(validPoints,worldPoints(valid,:),"projective");

reprojectedPoints = transformPointsInverse(tform, worldPoints(valid,:));

figure(1)
imshow(I)
hold on
plot(validPoints(:,1),validPoints(:,2), 'rx', MarkerSize=20, LineWidth=3)
plot(reprojectedPoints(:,1),reprojectedPoints(:,2),'go',MarkerSize=20,LineWidth=3)
for i = 1:size(reprojectedPoints,1)
    text(reprojectedPoints(i,1),reprojectedPoints(i,2), string(i))
end
hold off




[J,RJ] = imwarp(I, tform);

ptsTransformed = transformPointsForward(tform,validPoints);

figure(2)
imshow(J,RJ)
hold on
plot(ptsTransformed(:,1), ptsTransformed(:,2), 'rx', MarkerSize=10, LineWidth=2);
hold off;



