n = 2001;
zetaMax = 20;


filename = "bodewadt.nc";
if isfile(filename)
    delete(filename)
end


[zeta,f,g,h,gprime,hprime] = bodewadtNondim(zetaMax,n);

gprime0 = gprime(1);

nccreate(filename,"zeta",Dimensions={"zeta",n})
nccreate(filename,"f",Dimensions={"zeta",n})
nccreate(filename,"g",Dimensions={"zeta",n})
nccreate(filename,"h",Dimensions={"zeta",n})
nccreate(filename,"gprime",Dimensions={"zeta",n})
nccreate(filename,"hprime",Dimensions={"zeta",n})

ncwrite(filename,"zeta",zeta)
ncwrite(filename,"f",f)
ncwrite(filename,"g",g)
ncwrite(filename,"h",h)
ncwrite(filename,"gprime",h)
ncwrite(filename,"hprime",h)
ncwriteatt(filename,"/","gprime0",gprime0)
