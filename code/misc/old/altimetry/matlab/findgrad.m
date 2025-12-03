function mxy = findgrad(S,R,P)

SP = S-P;
RP = R-P;

ac = [S(1)-P(1), S(3)-P(3); R(1)-P(1), R(3)-P(3)]\[P(2)-S(2);P(2)-R(2)];
a = ac(1); c = ac(2);

sprp = SP/norm(SP) - RP/norm(RP);

d = sprp(1);
e = sprp(2);
f = sprp(3);

mxy = [a, 1; d, e] \ [c; f];
mxy = mxy(1) + j*mxy(2);


end