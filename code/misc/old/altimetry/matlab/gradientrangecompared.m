D = 530; % mm. radius of tank from centre to camera/screen

z_camera = -250; % mm. water is ~350mm deep
R = [0, -D, z_camera];
P = @(theta,r) [-r*sin(theta), r*cos(theta), 0];


screenwidth = 600;
screenheight = 300;
screenbottom = -300;


X = [-screenwidth/2,screenwidth/2,screenwidth/2,-screenwidth/2];
Z = [screenbottom,screenbottom,screenbottom+screenheight,screenbottom+screenheight];


Y = D*ones(size(Z));

figure(3)
nt = 2000;
nr = 20;
nmax = 500;
cmap = winter(nr);
k = 1;
maxradius = zeros(nr,1);
for r = linspace(0,nmax,nr)
points = zeros(2,nt);
i = 1;
for theta = linspace(-pi/2,pi/2,nt)
    Mxy = arrayfun(@(x,y,z) findgradfixed([x,y,z],R,P(theta,r)),X,Y,Z);
    Mxy = Mxy*exp(-j*theta);
    points(1,i:i+3) = real(Mxy);
    points(2,i:i+3) = imag(Mxy);
    i = i+4;
end
% c = [1 0 0]*(1 - r/500) + [0 0 1]*r/500;
c = cmap(k,:);
[x,y] = exterioroutline(points(1,:),points(2,:),181,pi/2);
% plot(x,y,Color=c,LineWidth=1)
maxradius(k) = min(sqrt(x.^2 + y.^2));
k = k + 1;
end

plot(linspace(0,nmax,nr)',maxradius)
xlim([0,nmax])
% ylim([0,1])
xlabel('r')
ylabel('magnitude of smallest unobservable gradient')
% axis equal
% set(gca,'Color','#EEEEEE')
% colorbar

grid on