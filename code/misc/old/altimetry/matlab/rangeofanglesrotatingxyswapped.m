D = 530; % mm. radius of tank from centre to camera/screen
r = 200; % offset of region of observation from centre of tank

z_camera = -250; % mm. water is ~350mm deep
R = [0, -D, z_camera];
P = @(theta) [-r*sin(theta), r*cos(theta), 0];


screenwidth = 600;
screenheight = 300;
screenbottom = -300;

res = 20;
% [Y,Z] = meshgrid(linspace(-screenwidth/2,screenwidth/2,res),linspace(screenbottom, screenbottom+screenheight,res));

X = [linspace(-screenwidth/2,screenwidth/2-screenwidth/res,res-1),...
    screenwidth/2*ones(1,res-1),...
    linspace(screenwidth/2,-screenwidth/2+screenwidth/res,res-1),...
    -screenwidth/2*ones(1,res)];
Z = [screenbottom*ones(1,res-1),...
    linspace(screenbottom, screenbottom+screenheight-screenheight/res,res-1),...
    (screenbottom+screenheight)*ones(1,res-1),...
    linspace(screenbottom+screenheight, screenbottom,res)];


Y = D*ones(size(Z));

figure(2)
clf()
hold on
warning('off','all')

xbounds = [0,0];
ybounds = [0,0];
thetabounds = [-pi/2,pi/2];

for theta = linspace(thetabounds(1),thetabounds(2),500)
    Mxy = arrayfun(@(x,y,z) findgradfixed([x,y,z],R,P(theta)),X,Y,Z);
    Mxy = Mxy*exp(-j*theta);
    p = polyshape(real(Mxy(:)),imag(Mxy(:)));
    plot(p,FaceColor='w',FaceAlpha=1,EdgeColor='none')
    xbounds(1) = min(xbounds(1),min(real(Mxy(:))));
    xbounds(2) = max(xbounds(2),max(real(Mxy(:))));
    ybounds(1) = min(ybounds(1),min(imag(Mxy(:))));
    ybounds(2) = max(ybounds(2),max(imag(Mxy(:))));
end
for theta = [0,pi/6,pi/3,pi/2]
    Mxy = arrayfun(@(x,y,z) findgradfixed([x,y,z],R,P(theta)),X,Y,Z);
    Mxy = Mxy*exp(-j*theta);
    p = polyshape(real(Mxy(:)),imag(Mxy(:)));
    plot(p,FaceColor='none',FaceAlpha=0,EdgeColor='b')
end
xline(0)
yline(0)
hold off
xlabel('m_x')
ylabel('m_y')
axis equal
xlim([xbounds(1)-0.1,xbounds(2)+0.1])
ylim([ybounds(1)-0.1,ybounds(2)+0.1])
set(gca,'Color','#888888')

% text(1.5,-0.6,'\theta = 0')
% text(1.3,-1.8,'\theta = \pi/6')
% text(0.35,-2.2,'\theta = \pi/3')
% text(-0.6,-2,'\theta = \pi/2')

title('r = '+string(r)+', \theta\in['+string(thetabounds(1))+', '+string(thetabounds(2))+']')

