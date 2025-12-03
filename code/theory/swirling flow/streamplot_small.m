S_A = 15;
T = 2.5;
OmegaT = 0.1;
omega = 0.05;
OmegaC = 0.12;
zMax = 0.2;
n = 1001;

OmegaD = omega + OmegaT;
s = OmegaC / OmegaD;
nu = SW_Kviscosity(T,'C',S_A,'ppt');
delta = sqrt(nu/OmegaD);

[zeta, f, g, h] = oneDiscNondim(s,zMax/delta,n);

u_r = @(r,z) r.*OmegaD.*interp1(zeta,f,z/delta);
u_th = @(r,z) r.*OmegaD.*interp1(zeta,g,z/delta)-r.*OmegaD;
w = @(z) sqrt(OmegaD*nu).*interp1(zeta,h,z/delta);

x = linspace(0.1,0.2,100);
y = linspace(-0.1,0.1,100);
z = linspace(0.0001,0.2,100);

[X,Y,Z] = meshgrid(x,y,z);
R = sqrt(X.^2 + Y.^2);
Theta = atan2(Y,X);

U_r = u_r(R,Z);
U_th = u_th(R,Z);
W = w(Z);

U = U_r.*cos(Theta) - U_th.*sin(Theta);
V = U_r.*sin(Theta) + U_th.*cos(Theta);

X_mm = X*1000;
Y_mm = Y*1000;
Z_mm = Z*1000;

U_mm = U*1000;
V_mm = V*1000;
W_mm = W*1000;
SPD_mm = sqrt(U_mm.^2 + V_mm.^2 + W_mm.^2);

% [startR,startTh,startZ] = meshgrid([10 20 30 40 50],[0 2*pi/3 4*pi/3],15);
% startTh = startTh + (pi/2)*(startR/30);
% 
% 
% 
% startX = startR.*cos(startTh);
% startY = startR.*sin(startTh);

[startX,startY,startZ] = meshgrid(100,linspace(-50,100,10),linspace(1,10,4));

verts = stream3(X_mm,Y_mm,-Z_mm,U_mm,V_mm,-W_mm,startX,startY,-startZ);
clf

% 
hold on
[X,Y,Z] = cylinder(240,100);
Z = Z*4;
h = mesh(X,Y,Z,FaceColor='White',EdgeColor='#BBB');
fill3(X(1,:),Y(1,:),Z(1,:),'white',EdgeColor='#BBB')
fill3(X(2,:),Y(2,:),Z(2,:),'white',EdgeColor='#BBB')



maxSpd = max(SPD_mm,[],'all');
minSpd = min(SPD_mm,[],'all');

minc = 0;
maxc = 0;



for i=1:numel(verts)
    xyz = verts{i};
    c = interp3(X_mm,Y_mm,-Z_mm,SPD_mm,xyz(:,1),xyz(:,2),xyz(:,3));
    r = interp3(X_mm,Y_mm,-Z_mm,R*1000,xyz(:,1),xyz(:,2),xyz(:,3));
    % c = c./r;
    minc = min([minc; c]);
    maxc = max([maxc; c]);
    surf = surface([xyz(:,1) xyz(:,1)],[xyz(:,2) xyz(:,2)],[xyz(:,3) xyz(:,3)],[c c],FaceColor="none",LineWidth=1.5,EdgeColor="interp",EdgeAlpha=0.7);
end
colormap(turbo)
clim([minc maxc])

view(3)
camproj('perspective')

% axis equal
% pbaspect([1,1,0.4])
daspect([1 1 1])
xlim([100 200])
ylim([-50 50])


set(gca,'Box','off','XColor','none','YColor','none','ZColor','none')
hold on
xl = xlim; yl = ylim; zl = zlim;
zl(2) = 0;

% X axis through (0,0,0)
plot3([xl(1) xl(2)], [0 0], [0 0], 'k-', 'LineWidth',0.5)

% Y axis
plot3([0 0], [yl(1) yl(2)], [0 0], 'k-', 'LineWidth',0.5)

% Z axis
plot3([0 0], [0 0], [zl(1) zl(2)], 'k-', 'LineWidth',0.5)

for x = floor(xl(1)):ceil(xl(2))
    if x ~= 0 && mod(x,50) == 0
        plot3([x x],[0 0],[0 0],'k.')
        text(x,0,0,num2str(x),'VerticalAlignment','top','HorizontalAlignment','center','Color','k')
    end
end


for y = floor(yl(1)):ceil(yl(2))
    if y ~= 0 && mod(y,50) == 0
        plot3([0 0],[y y],[0 0],'k.')
        text(0,y,0,num2str(y),'VerticalAlignment','top','HorizontalAlignment','center','Color','k')
    end
end

for z = floor(zl(1)):ceil(zl(2))
    if z ~= 0 && mod(z,5) == 0
        plot3([0 0],[0 0],[z z],'k.')
        text(0,0,z,num2str(z),'VerticalAlignment','top','HorizontalAlignment','center','Color','k')
    end
end

view(60,-15)

% colorbar
% 
% set(gcf, 'color', 'none');    
% set(gca, 'color', 'none');
% exportgraphics(gca,'streamplot.pdf',Resolution=300,ContentType='vector',BackgroundColor="none")
