%% Import depth maps
Z0 = imread('/Volumes/sammy/river/photogrammetry/exp200.0/exp200.0.png');
Z1 = imread('/Volumes/sammy/river/photogrammetry/exp200.1/exp200.1.png');

scale = 0.065/2/0.1;
zrender_constant = 6.25;
Xvec = linspace(-1.3/2*scale,1.3/2*scale,size(Z0,1));
Yvec = Xvec;
[X,Y] = meshgrid(Xvec,Yvec);


Z0 = double(Z0)*scale/65535/zrender_constant;
Z1 = double(Z1)*scale/65535/zrender_constant;
Zd = Z0-Z1;
meltrate = Zd*1000/0.5;


%% Plot
imagesc(Xvec,Yvec,meltrate,[-5,5])
colorbar
colormap jet
title('Vertical melt rate (mm/hr)')