I = imread("/Volumes/sammy/river/piv/PIVC4x/images/frame00005.jpg");

figure(1);
imshow(I)
[x,y] = getpts;

%%

gaps = sqrt((x(2:end)-x(1:end-1)).^2 + (y(2:end)-y(1:end-1)).^2);
gapcentres = 0.5*(x(2:end)+x(1:end-1));
p = polyfit(gapcentres,gaps/10.0,1);

figure(2);
plot(gapcentres,gaps/10.0)
hold on
plot(gapcentres,p(1)*gapcentres + p(2))
hold off
xlabel("x (px)")
ylabel("Scale (px/mm)")
format shortE
display(p)