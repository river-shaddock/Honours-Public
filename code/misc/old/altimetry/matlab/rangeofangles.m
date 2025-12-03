r = 530; % mm. radius of tank from centre to camera/screen
offset = 150; % offset of region of observation from centre of tank

z_camera = -250; % mm. water is ~350mm deep
R = [-r, 0, z_camera];
P = [offset, 0, 0];

thetai = atan((r+offset)/(-z_camera))*180/pi;
display(thetai)

screenwidth = 440;
screenheight = 250;
screenbottom = -250;

res = 300;
[Y,Z] = meshgrid(linspace(-screenwidth/2,screenwidth/2,res),linspace(screenbottom, screenbottom+screenheight,res));
X = r*ones(size(Z));

Mxy = arrayfun(@(x,y,z) findgrad([x,y,z],R,P),X,Y,Z);
[C,I] = min(abs(Mxy),[],"all");



clf()
subplot(1,3,1)
hold on
imagesc([-screenwidth/2,screenwidth/2],[screenbottom, screenbottom+screenheight],real(Mxy));
plot(Y(I),Z(I),'kx')
hold off
colorbar
xlim([-screenwidth/2,screenwidth/2])
ylim([screenbottom, screenbottom+screenheight])
title('M_x')
xlabel('y')
ylabel('z')

subplot(1,3,2)
hold on
imagesc([-screenwidth/2,screenwidth/2],[screenbottom, screenbottom+screenheight],imag(Mxy));
plot(Y(I),Z(I),'kx')
hold off
colorbar
xlim([-screenwidth/2,screenwidth/2])
ylim([screenbottom, screenbottom+screenheight])
title('M_y')
xlabel('y')
ylabel('z')


subplot(1,3,3)
hold on
plot(imag(Mxy(:)),real(Mxy(:)),'k.')
plot(0,0,'wx')
hold off
xlabel('M_y')
ylabel('M_x')
xlim([-1,1])
ylim([-1,1])
axis equal
