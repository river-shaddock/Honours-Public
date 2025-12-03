S = linspace(0,3,1201);
n = 4001;
zetaMax = 20;


filename = "oneDiscHiRes.nc";
if isfile(filename)
    delete(filename)
end


fs = zeros([length(S) n]);
gs = zeros([length(S) n]);
hs = zeros([length(S) n]);
gprimes = zeros([length(S) n]);
hprimes = zeros([length(S) n]);
gprime0s = zeros([1 length(S)]);

for i = 1:length(S)
    s = S(i);
    disp(s)
    [zeta,f,g,h,gprime,hprime] = oneDiscNondim(s,zetaMax,n);
    fs(i,:) = f;
    gs(i,:) = g;
    hs(i,:) = h;
    gprimes(i,:) = gprime;
    hprimes(i,:) = hprime;
    gprime0s(i) = gprime(1);
end

nccreate(filename,"s",Dimensions={"s",length(S)})
nccreate(filename,"zeta",Dimensions={"zeta",n})

nccreate(filename,"f",Dimensions={"s",length(S),"zeta",n})
nccreate(filename,"g",Dimensions={"s",length(S),"zeta",n})
nccreate(filename,"h",Dimensions={"s",length(S),"zeta",n})
nccreate(filename,"gprime",Dimensions={"s",length(S),"zeta",n})
nccreate(filename,"hprime",Dimensions={"s",length(S),"zeta",n})
nccreate(filename,"gprime0",Dimensions={"s",length(S)})

ncwrite(filename,"s",S)
ncwrite(filename,"zeta",zeta)

ncwrite(filename,"f",fs)
ncwrite(filename,"g",gs)
ncwrite(filename,"h",hs)
ncwrite(filename,"gprime",hs)
ncwrite(filename,"hprime",hs)
ncwrite(filename,"gprime0",gprime0s)
