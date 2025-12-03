D = 530; % mm. radius of tank from centre to camera/screen
r = 170; % offset of region of observation from centre of tank

z_camera = -250; % mm. water is ~350mm deep
R = [-D, 0, z_camera];
P = @(theta) [r*cos(theta), r*sin(theta), 0];


screenwidth = 600;
screenheight = 300;
screenbottom = -300;

res = 20;
% [Y,Z] = meshgrid(linspace(-screenwidth/2,screenwidth/2,res),linspace(screenbottom, screenbottom+screenheight,res));

Y = [linspace(-screenwidth/2,screenwidth/2-screenwidth/res,res-1),...
    screenwidth/2*ones(1,res-1),...
    linspace(screenwidth/2,-screenwidth/2+screenwidth/res,res-1),...
    -screenwidth/2*ones(1,res)];
Z = [screenbottom*ones(1,res-1),...
    linspace(screenbottom, screenbottom+screenheight-screenheight/res,res-1),...
    (screenbottom+screenheight)*ones(1,res-1),...
    linspace(screenbottom+screenheight, screenbottom,res)];


X = D*ones(size(Z));

figure(2)
clf()
hold on
warning('off','all')
for theta = linspace(-2*pi/3,2*pi/3,500)
    Mxy = arrayfun(@(x,y,z) findgrad([x,y,z],R,P(theta)),X,Y,Z);
    Mxy = Mxy*exp(-j*theta);
    p = polyshape(imag(Mxy(:)),real(Mxy(:)));
    plot(p,FaceColor='w',FaceAlpha=1,EdgeColor='none')
end
for theta = [0,pi/6,pi/3,pi/2]
    Mxy = arrayfun(@(x,y,z) findgrad([x,y,z],R,P(theta)),X,Y,Z);
    Mxy = Mxy*exp(-j*theta);
    p = polyshape(imag(Mxy(:)),real(Mxy(:)));
    plot(p,FaceColor='none',FaceAlpha=0,EdgeColor='k')
end
xline(0)
yline(0)
hold off
xlabel('M_y')
ylabel('M_x')
axis equal
xlim([-2.1,2.1])
ylim([-2.6,0.6])
set(gca,'Color','#888888')
set(gca,'Xdir','reverse')

