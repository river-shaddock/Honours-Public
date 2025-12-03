s = 1.5;

zetaMax = 10;
n = 1001;

OmegaD = 1;
OmegaInf = s*OmegaD;

nu = 1;

[zeta, f, g, h, gprime, hprime] = oneDiscNondim(s,zetaMax,n);

u_r = @(r,zp) r.*OmegaD.*interp1(zeta,f,zp);
u_th = @(r,zp) r.*OmegaD.*interp1(zeta,g,zp)-r.*OmegaInf;
w = @(zp) sqrt(OmegaD*nu).*interp1(zeta,h,zp);

x = linspace(-10,10,200);
y = linspace(-10,10,200);
z = linspace(0.001,zetaMax,100);

[X,Y,Z] = meshgrid(x,y,z);
R = sqrt(X.^2 + Y.^2);
Theta = atan2(Y,X);

U_r = u_r(R,Z);
U_th = u_th(R,Z);
W = w(Z);

U = U_r.*cos(Theta) - U_th.*sin(Theta);
V = U_r.*sin(Theta) + U_th.*cos(Theta);

SPD = sqrt(U.^2 + V.^2 + W.^2);

[startR,startTh,startZ] = meshgrid(10,[0 2*pi/3 4*pi/3],[0.2 0.3 0.4]);
% startTh = startTh + (pi/2)*(startZ/0.2);

startX = startR.*cos(startTh);
startY = startR.*sin(startTh);

verts = stream3(X,Y,Z,U,V,W,startX,startY,startZ);
clf

% 
% hold on
% [X,Y,Z] = cylinder(240,100);
% Z = Z*4;
% h = mesh(X,Y,Z,FaceColor='White',EdgeColor='#BBB');
% fill3(X(1,:),Y(1,:),Z(1,:),'white',EdgeColor='#BBB')
% fill3(X(2,:),Y(2,:),Z(2,:),'white',EdgeColor='#BBB')
% 
% hold off


minc = 0;
maxc = 0;

skip = 600;
start = round(skip/2);

for i=1:numel(verts)
    xyz = verts{i};
    c = interp3(X,Y,Z,U_r,xyz(:,1),xyz(:,2),xyz(:,3));
    r = interp3(X,Y,Z,R*1000,xyz(:,1),xyz(:,2),xyz(:,3));
    minc = min([minc; c]);
    maxc = max([maxc; c]);
    surf = surface([xyz(:,1) xyz(:,1)],[xyz(:,2) xyz(:,2)],[xyz(:,3) xyz(:,3)],[c c],FaceColor="none",LineWidth=1.5,EdgeColor="interp",EdgeAlpha=0.7);
    cones = coneplot(X,Y,Z,U./SPD,V./SPD,W./SPD,xyz(start:skip:end,1),xyz(start:skip:end,2),xyz(start:skip:end,3),3,U_r,"linear");
    cones.EdgeColor = 'none';
    cones.FaceAlpha = 0.7;
    % set(cones, 'AutoScale', 'off', 'Scale', 1);
end
colormap(turbo)
clim([minc maxc])


view(3)
camproj('perspective')

% axis equal
% pbaspect([1,1,1])
daspect([1 1 0.5])
xlim([-10 10])
ylim([-10 10])


set(gca,'Box','off','XColor','none','YColor','none','ZColor','none')
hold on
xl = xlim; yl = ylim; zl = zlim;
zl(1) = 0;

% X axis through (0,0,0)
plot3([xl(1) xl(2)], [0 0], [0 0], 'k-', 'LineWidth',0.5)

% Y axis
plot3([0 0], [yl(1) yl(2)], [0 0], 'k-', 'LineWidth',0.5)

% Z axis
plot3([0 0], [0 0], [zl(1) zl(2)], 'k-', 'LineWidth',0.5)

for x = floor(xl(1)):ceil(xl(2))
    if x ~= 0 && mod(x,5) == 0
        plot3([x x],[0 0],[0 0],'k.')
        text(x,0,0,num2str(abs(x)),'VerticalAlignment','top','HorizontalAlignment','center')
    end
end

% text(xl(2),0,0,"x",'VerticalAlignment','middle','HorizontalAlignment','center')

for y = floor(yl(1)):ceil(yl(2))
    if y ~= 0 && mod(y,5) == 0
        plot3([0 0],[y y],[0 0],'k.')
        text(0,y,0,num2str(abs(y)),'VerticalAlignment','top','HorizontalAlignment','center')
    end
end

for z = floor(zl(1)):ceil(zl(2))
    if z ~= 0 && mod(z,5) == 0
        plot3([0 0],[0 0],[z z],'k.')
        text(0,0,z," "+num2str(z),'VerticalAlignment','middle','HorizontalAlignment','left')
    end
end

text(0,0,zl(2)+0.1,"\zeta",'VerticalAlignment','bottom','HorizontalAlignment','center')

view(60,-15)

cb = colorbar(gca,"south",Position=[0.42 0.1 0.2 0.02]);
ylabel(cb,"Radial velocity")
% 
% set(gcf, 'color', 'none');    
% set(gca, 'color', 'none');
exportgraphics(gca,'streamplot_nondim_1.5.pdf',Resolution=300)
