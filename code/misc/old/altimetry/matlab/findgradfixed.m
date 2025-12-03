function mxy = findgradfixed(S,R,P)

SP = S-P;
RP = R-P;

bc = [S(2)-P(2), S(3)-P(3); R(2)-P(2), R(3)-P(3)]\[P(1)-S(1);P(1)-R(1)];
b = bc(1); c = bc(2);

sprp = SP/norm(SP) - RP/norm(RP);

d = sprp(1);
e = sprp(2);
f = sprp(3);

mxy = [1, b; d, e] \ [c; f];
mxy = mxy(1) + j*mxy(2);


end