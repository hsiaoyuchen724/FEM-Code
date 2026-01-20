infile = fopen('input6.txt','r');
[ndime,nnode,nelem,nelnd,npres,ntrac,mate,coor,conn,pres,trac] = ReadInput(infile);
fclose(infile);
mglob = GlobMass(ndime,nnode,nelem,nelnd,mate,coor,conn);
kglob = GlobStif(ndime,nnode,nelem,nelnd,mate,coor,conn);
mpres = mglob;
kpres = kglob;
for i = 1:npres
    ir = ndime*(pres(1,i)-1)+pres(2,i);
    for ic = 1:ndime*nnode
        mpres(ir,ic) = 0;
        mpres(ic,ir) = 0;
        kpres(ir,ic) = 0;
        kpres(ic,ir) = 0;
    end
    mpres(ir,ir) = 1.;
end
mpresroot = sqrtm(mpres);
mpresrootinv = inv(mpresroot);
hpres = mpresrootinv*(kpres*mpresrootinv);
[q,lambda,~] = svd(hpres);
lambdasort = zeros(ndime*nnode,1);
for i = 1:ndime*nnode
    lambdasort(i) = lambda(i,i);
end
lambdasort = sort(lambdasort);
nmod = mate(10);
if(ndime == 2)
    nmodrbm = 10;
else
    nmodrbm = 6;
end
u = zeros(nnode*ndime,nmod);
for k = 1:nmod
    for i = 1:nnode*ndime
        if((lambda(i,i)-lambdasort(nmodrbm+k))^2 < 1e-8)
            ipick = i;
            break;
        end
    end
    u(:,k) = mpresrootinv*q(:,ipick);
end


outfile = fopen('output6.txt','w');
for k = 1:nmod
    fprintf(outfile,'Mode %d: %f Hz\n', k, sqrt(lambdasort(nmodrbm+k)));
    fprintf(outfile,'*NODE\n');
    fprintf(outfile,'node#-u1-u2\n');
    for i = 1:nnode
        fprintf(outfile, '%d %f %f\n', i, u(2*i-1,k), u(2*i,k));
    end
end


function [ndime,nnode,nelem,nelnd,npres,ntrac,mate,coor,conn,pres,trac] = ReadInput(infile)
    cellarray = textscan(infile, '%s');
    ndime = str2num(cellarray{1}{3});
    mate = zeros(3,1);
    mate(1) = str2num(cellarray{1}{6});
    mate(2) = str2num(cellarray{1}{8});
    mate(3) = str2num(cellarray{1}{10});
    mate(4) = str2num(cellarray{1}{12});
    mate(5) = str2num(cellarray{1}{14});
    mate(6) = str2num(cellarray{1}{16});
    mate(7) = str2num(cellarray{1}{18});
    mate(8) = str2num(cellarray{1}{20});
    mate(9) = str2num(cellarray{1}{22});
    mate(10) = str2num(cellarray{1}{24});
    nnode = str2num(cellarray{1}{27});
    ind = 28;
    coor = zeros(ndime, nnode);
    for i = 1:nnode
        for j = 1:ndime;
            ind = ind+1;
            coor(j,i) = str2num(cellarray{1}{ind});
        end
    end

    num = nnode*ndime;
    nelem = str2num(cellarray{1}{num+31});
    nelnd = str2num(cellarray{1}{num+33});
    ind = num+34;
    conn = zeros (nelnd, nelem);
    for i = 1:nelem
	    for j = 1:nelnd
		    ind = ind+1;
		    conn(j,i) = str2num(cellarray{1}{ind});
	    end
    end

    num = num + nelnd * nelem;
    npres = str2num(cellarray{1}{num + 37});
    ind = num+38;
    if (npres > 0)
        pres = zeros (3, npres);
        for i = 1:npres
		    for j = 1:3
			    ind = ind+1;
			    pres(j,i) = str2num(cellarray{1}{ind});
		    end
        end
    else
        pres = zeros (3, 1);
    end
    
    num = num + npres * 3;
    ntrac = str2num(cellarray{1}{num + 40});
    ind = num+41;
    trac = zeros(2+ndime, ntrac);
    for i = 1:ntrac
	    for j = 1:(2+ndime)
		    ind = ind+1;
		    trac(j, i) = str2num(cellarray{1}{ind});
	    end
    end
end

function cmat = MatStif(ndime,mate)
    emod = mate(2);
    nu = mate(3);
    cmat = zeros(ndime,ndime,ndime,ndime);
    if(ndime == 2)
        if(mate(1) == 1)
            C = [1-nu, nu, 0; nu, 1-nu, 0; 0 0 0.5*(1-2*nu)]*emod/(1+nu)/(1-2*nu);
        else
            C = [1, nu, 0; nu, 1, 0; 0 0 0.5*(1-nu)]*emod/(1-nu*nu);
        end
        for i = 1:2
            for j = 1:2
                ind1 = switchInd2(i,j);
                for k = 1:2
                    for l = 1:2
                        ind2 = switchInd2(k,l);
                        cmat(i,j,k,l) = C(ind1,ind2);
                    end
                end
            end
        end
    else
        lambda = emod*nu/(1+nu)/(1-2*nu);
        mu = 0.5*emod/(1+nu);
        C = [lambda+2*mu, lambda, lambda, 0, 0, 0; lambda, lambda+2*mu, lambda, 0, 0, 0; lambda, lambda, lambda+2*mu, 0, 0, 0; 0, 0, 0, mu, 0, 0; 0, 0, 0, 0, mu, 0; 0, 0, 0, 0, 0, mu];
        for i = 1:3
            for j = 1:3
                ind1 = switchInd3(i,j);
                for k = 1:3
                    for l = 1:3
                        ind2 = switchInd3(k,l);
                        cmat(i,j,k,l) = C(ind1,ind2);
                    end
                end
            end
        end
    end
end

function ind = switchInd2(i,j)
    if(i == 1 && j == 1)
        ind = 1;
    elseif(i == 2 && j == 2)
        ind = 2;
    elseif((i == 1 && j == 2) || (i == 2 && j == 1))
        ind = 3;
    else
        disp('Wrong i & j.');
    end
end

function ind = switchInd3(i,j)
    if(i == 1 && j == 1)
        ind = 1;
    elseif(i == 2 && j == 2)
        ind = 2;
    elseif(i == 3 && j == 3)
        ind = 3;
    elseif((i == 2 && j == 3) || (i == 3 && j == 2))
        ind = 4;
    elseif((i == 1 && j == 3) || (i == 3 && j == 1))
        ind = 5;
    elseif((i == 1 && j == 2) || (i == 2 && j == 1))
        ind = 6;
    else
        disp('Wrong i & j.');
    end
end

function kel = ElemStif(iel,ndime,nelnd,coor,conn,mate)
    kuu = zeros(ndime*nelnd,ndime*nelnd);
    kau = zeros(ndime*ndime,ndime*nelnd);
    kua = zeros(ndime*nelnd,ndime*ndime);
    kaa = zeros(ndime*ndime,ndime*ndime);
    coorie = zeros(ndime,nelnd);
    xii = zeros(ndime,1);
    dxdxi = zeros(ndime,ndime);
    dNdx = zeros(nelnd,ndime);
    M = numIntegPt(ndime,nelnd);
    xi = IntegPt(ndime,nelnd,M);
    w = integWt(ndime,nelnd,M);
    for a = 1:nelnd
        for i = 1:ndime
            coorie(i,a) = coor(i,conn(a,iel));
        end
    end
    dNdxi = ShpFuncDeri(nelnd,ndime,xii);
    for i = 1:ndime
        for j = 1:ndime
            for a = 1:nelnd
                dxdxi(i,j) = dxdxi(i,j)+coorie(i,a)*dNdxi(a,j);
            end
        end
    end
    jcb0 = det(dxdxi);
    for im = 1:M
        for i = 1:ndime
            xii(i) = xi(i,im);
        end
        dNdxi = ShpFuncDeri(nelnd,ndime,xii);
        dxdxi(:) = 0;
        for i = 1:ndime
            for j = 1:ndime
                for a = 1:nelnd
                    dxdxi(i,j) = dxdxi(i,j)+coorie(i,a)*dNdxi(a,j);
                end
            end
        end
        dxidx = inv(dxdxi);
        jcb = det(dxdxi);
        dNdx(:) = 0.;
        for a = 1:nelnd
            for i = 1:ndime
                for j = 1:ndime
                    dNdx(a,i) = dNdx(a,i)+dNdxi(a,j)*dxidx(j,i);
                end
            end
        end
        cmat = MatStif(ndime,mate);
        for a = 1:nelnd
            for i = 1:ndime
                for b = 1:nelnd
                    for k = 1:ndime
                        ir = ndime*(a-1)+i;
                        ic = ndime*(b-1)+k;
                        for j = 1:ndime
                            for l = 1:ndime
                                kuu(ir,ic) = kuu(ir,ic)+cmat(i,j,k,l)*dNdx(a,j)*dNdx(b,l)*w(im)*jcb;
                            end
                        end
                    end
                end
            end
        end
        for a = 1:nelnd
            for i = 1:ndime
                for m = 1:ndime
                    for k = 1:ndime
                        ir = ndime*(a-1)+i;
                        ic = ndime*(m-1)+k;
                        for j = 1:ndime
                            for l = 1:ndime
                                tmp = cmat(i,j,k,l)*dNdx(a,j)*(xii(m)*dxidx(m,l)*jcb0/jcb)*w(im)*jcb;
                                kau(ic,ir) = kau(ic,ir)+tmp;
                                kua(ir,ic) = kua(ir,ic)+tmp;
                            end
                        end
                    end
                end
            end
        end
        for m = 1:ndime
            for i = 1:ndime
                for n = 1:ndime
                    for k = 1:ndime
                        ir = ndime*(m-1)+i;
                        ic = ndime*(n-1)+k;
                        for j = 1:ndime
                            for l = 1:ndime
                                kaa(ir,ic) = kaa(ir,ic)+cmat(i,j,k,l)*xii(m)*dxidx(m,j)*xii(n)*dxidx(n,l)*jcb0/jcb*jcb0/jcb*w(im)*jcb;
                            end
                        end
                    end
                end
            end
        end
    end
    kel = kuu-kua*(kaa\kau);
end

function M = numIntegPt(ndime,nelnd)
    if (ndime == 1)
        M = 2;
    elseif (ndime == 2)
        if (nelnd == 3)
            M = 1;
        end
        if (nelnd == 6)
            M = 4;
        end
        if (nelnd == 4)
            M = 4;
        end
        if (nelnd == 8)
            M = 9;
        end
    elseif (ndime == 3)
        if (nelnd == 4)
            M = 1 ;
        end
        if (nelnd == 10)
            M = 4;
        end
        if (nelnd == 8)
            M = 8;
        end
        if (nelnd == 20)
            M = 27;
        end
    end
end    

function xi = IntegPt(ndime,nelnd,M)
    xi = zeros(ndime,M)
    if (ndime == 1)
        xi(1,1) = -0.577350269;
        xi(1,2) = 0.577350269;
    elseif (ndime == 2)
        if (nelnd == 3)
            xi(1,1) = 1/3.;
            xi(2,1) = 1/3.;
        end
        if (nelnd == 6)
            xi(1,1) = 1/3.;
            xi(2,1) = 1/3.;
            xi(1,2) = 0.6;
            xi(2,2) = 0.2;
            xi(1,3) = 0.2;
            xi(2,3) = 0.6;
            xi(1,4) = 0.2;
            xi(2,4) = 0.2;
        end
        if (nelnd == 4)
            xi(1,1) = -0.577350269;
            xi(2,1) = -0.577350269;
            xi(1,2) = 0.577350269;
            xi(2,2) = -0.577350269;
            xi(1,3) = -0.577350269;
            xi(2,3) = 0.577350269;
            xi(1,4) = 0.577350269;
            xi(2,4) = 0.577350269;
        end
        if (nelnd == 8)
            xi(1,1) = -0.774596669;
            xi(2,1) = -0.774596669;
            xi(1,2) = 0;
            xi(2,2) = -0.774596669;
            xi(1,3) = 0.774596669;
            xi(2,3) = -0.774596669;
            xi(1,4) = -0.774596669;
            xi(2,4) = 0;
            xi(1,5) = 0;
            xi(2,5) = 0;
            xi(1,6) = 0.774596669;
            xi(2,6) = 0;
            xi(1,7) = -0.774596669;
            xi(2,7) = 0.774596669;
            xi(1,8) = 0.;
            xi(2,8) = 0.774596669;
            xi(1,9) = 0.774596669;
            xi(2,9) = 0.774596669;
        end
    elseif (ndime == 3)
        if (nelnd == 4)
            xi(1,1) = 0.25;
            xi(2,1) = 0.25;
            xi(3,1) = 0.25;
        end
        if (nelnd == 10)
            xi(1,1) = 0.58541020;
            xi(2,1) = 0.13819660;
            xi(3,1) = 0.13819660;
            xi(1,2) = 0.13819660;
            xi(2,2) = 0.58541020;
            xi(3,2) = 0.13819660;
            xi(1,3) = 0.13819660;
            xi(2,3) = 0.13819660;
            xi(3,3) = 0.58541020;
            xi(1,4) = 0.13819660;
            xi(2,4) = 0.13819660;
            xi(3,4) = 0.13819660;
        end
        if (nelnd == 8)
            xi(1,1) = -0.5773502692;
            xi(2,1) = -0.5773502692;
            xi(3,1) = -0.5773502692;
            xi(1,2) = 0.5773502692;
            xi(2,2) = -0.5773502692;
            xi(3,2) = -0.5773502692;
            xi(1,3) = -0.5773502692;
            xi(2,3) = 0.5773502692;
            xi(3,3) = -0.5773502692;
            xi(1,4) = 0.5773502692;
            xi(2,4) = 0.5773502692;
            xi(3,4) = -0.5773502692;
            xi(1,5) = -0.5773502692;
            xi(2,5) = -0.5773502692;
            xi(3,5) = 0.5773502692;
            xi(1,6) = 0.5773502692;
            xi(2,6) = -0.5773502692;
            xi(3,6) = 0.5773502692;
            xi(1,7) = -0.5773502692;
            xi(2,7) = 0.5773502692;
            xi(3,7) = 0.5773502692;
            xi(1,8) = 0.5773502692;
            xi(2,8) = 0.5773502692;
            xi(3,8) = 0.5773502692;
        end
        if (nelnd == 20)
            xi(1,1) = -0.7745966692;
            xi(2,1) = -0.7745966692;
            xi(3,1) = -0.7745966692;
            xi(1,2) = 0;
            xi(2,2) = -0.7745966692;
            xi(3,2) = -0.7745966692;
            xi(1,3) = 0.7745966692;
            xi(2,3) = -0.7745966692;
            xi(3,3) = -0.7745966692;
            xi(1,4) = -0.7745966692;
            xi(2,4) = 0;
            xi(3,4) = -0.7745966692;
            xi(1,5) = 0;
            xi(2,5) = 0;
            xi(3,5) = -0.7745966692;
            xi(1,6) = 0.7745966692;
            xi(2,6) = 0;
            xi(3,6) = -0.7745966692;
            xi(1,7) = -0.7745966692;
            xi(2,7) = 0.7745966692;
            xi(3,7) = -0.7745966692;
            xi(1,8) = 0;
            xi(2,8) = 0.7745966692;
            xi(3,8) = -0.7745966692;
            xi(1,9) = 0.7745966692;
            xi(2,9) = 0.7745966692;
            xi(3,9) = -0.7745966692;
            xi(1,10) = -0.7745966692;
            xi(2,10) = -0.7745966692;
            xi(3,10) = 0;
            xi(1,11) = 0;
            xi(2,11) = -0.7745966692;
            xi(3,11) = 0;
            xi(1,12) = 0.7745966692;
            xi(2,12) = -0.7745966692;
            xi(3,12) = 0;
            xi(1,13) = -0.7745966692;
            xi(2,13) = 0;
            xi(3,13) = 0;
            xi(1,14) = 0;
            xi(2,14) = 0;
            xi(3,14) = 0;
            xi(1,15) = 0.7745966692;
            xi(2,15) = 0;
            xi(3,15) = 0;
            xi(1,16) = -0.7745966692;
            xi(2,16) = 0.7745966692;
            xi(3,16) = 0;
            xi(1,17) = 0;
            xi(2,17) = 0.7745966692;
            xi(3,17) = 0;
            xi(1,18) = 0.7745966692;
            xi(2,18) = 0.7745966692;
            xi(3,18) = 0;
            xi(1,19) = -0.7745966692;
            xi(2,19) = -0.7745966692;
            xi(3,19) = 0.7745966692;
            xi(1,20) = 0;
            xi(2,20) = -0.7745966692;
            xi(3,20) = 0.7745966692;
            xi(1,21) = 0.7745966692;
            xi(2,21) = -0.7745966692;
            xi(3,21) = 0.7745966692;
            xi(1,22) = -0.7745966692;
            xi(2,22) = 0;
            xi(3,22) = 0.7745966692;
            xi(1,23) = 0;
            xi(2,23) = 0;
            xi(3,23) = 0.7745966692;
            xi(1,24) = 0.7745966692;
            xi(2,24) = 0;
            xi(3,24) = 0.7745966692;
            xi(1,25) = -0.7745966692;
            xi(2,25) = 0.7745966692;
            xi(3,25) = 0.7745966692;
            xi(1,26) = 0;
            xi(2,26) = 0.7745966692;
            xi(3,26) = 0.7745966692;
            xi(1,27) = 0.7745966692;
            xi(2,27) = 0.7745966692;
            xi(3,27) = 0.7745966692;
        end
    end
end

function w = integWt(ndime,nelnd,M)
w = zeros(M,1);
if (ndime == 1)
        w(1) = 1.0;
        w(2) = 1.0;
    elseif (ndime == 2)
        if (nelnd == 3)
            w(1) = 0.5;
        end
        if (nelnd == 6)
            w(1) = -27/96.;
            w(2) = 25/96.;
            w(3) = 25/96;
            w(4) = 25/96;
        end
        if (nelnd == 4)
            w(1) = 1;
            w(2) = 1;
            w(3) = 1;
            w(4) = 1;
        end
        if (nelnd == 8)
            w(1) = 0.308641974;
            w(2) = 0.493827159;
            w(3) = 0.308641974;
            w(4) = 0.493827159;
            w(5) = 0.790123455;
            w(6) = 0.493827159;
            w(7) = 0.308641974;
            w(8) = 0.493827159;
            w(9) = 0.308641974;
        end
    elseif (ndime == 3)
        if (nelnd == 4)
            w(1) = 1/6;
        end
        if (nelnd == 10)
            w(1) = -1/24;
            w(2) = -1/24;
            w(3) = -1/24;
            w(4) = -1/24;
        end
        if (nelnd == 8)
            w(1) = 1;
            w(2) = 1;
            w(3) = 1;
            w(4) = 1;
            w(5) = 1;
            w(6) = 1;
            w(7) = 1;
            w(8) = 1;
        end
        if (nelnd == 20)
            w(1) = 0.171467763;
            w(2) = 0.274348421;
            w(3) = 0.171467763;
            w(4) = 0.274348421;
            w(5) = 0.438957474;
            w(6) = 0.274348421;
            w(7) = 0.171467763;
            w(8) = 0.274348421;
            w(9) = 0.171467763;
            w(10) = 0.274348421;
            w(11) = 0.438957474;
            w(12) = 0.274348421;
            w(13) = 0.438957474;
            w(14) = 0.702331959;
            w(15) = 0.438957474;
            w(16) = 0.274348421;
            w(17) = 0.438957474;
            w(18) = 0.274348421;
            w(19) = 0.171467763;
            w(20) = 0.274348421;
            w(21) = 0.171467763;
            w(22) = 0.274348421;
            w(23) = 0.438957474;
            w(24) = 0.274348421;
            w(25) = 0.171467763;
            w(26) = 0.274348421;
            w(27) = 0.171467763;
        end
    end
end

function N = ShpFunc(nelnd,ndime,xii)
    N = zeros(nelnd,1);
    if (ndime == 1)
        N(1) = 0.5*(1.+xii(1));
        N(2) = 0.5*(1.-xii(1));
    elseif (ndime == 2)
        if (nelnd == 3)
            N(1) = xii(1);
            N(2) = xii(2);
            N(3) = 1-xii(1)-xii(2);
        end
        if (nelnd == 6)
            N(1) = (2*xii(1)-1)*xii(1);
            N(2) = (2*xii(2)-1)*xii(2);
            N(3) = (2*(1-xii(1)-xii(2))-1)*(1-xii(1)-xii(2));
            N(4) = 4*xii(1)*xii(2);
            N(5) = 4*xii(2)*(1-xii(1)-xii(2));
            N(6) = 4*xii(1)*(1-xii(1)-xii(2));
        end
        if (nelnd == 4)
            N(1) = 0.25*(1-xii(1))*(1-xii(2));
            N(2) = 0.25*(1+xii(1))*(1-xii(2));
            N(3) = 0.25*(1+xii(1))*(1+xii(2));
            N(4) = 0.25*(1-xii(1))*(1+xii(2));
        end
        if (nelnd == 8)
            N(1) = -0.25*(1-xii(1))*(1-xii(2))*(1+xii(1)+xii(2));
            N(2) = 0.25*(1+xii(1))*(1-xii(2))*(xii(1)-xii(2)-1);
            N(3) = 0.25*(1+xii(1))*(1+xii(2))*(xii(1)+xii(2)-1);
            N(4) = 0.25*(1-xii(1))*(1+xii(2))*(xii(2)-xii(1)-1);
            N(5) = 0.5*(1-xii(1)*xii(1))*(1-xii(2));
            N(6) = 0.5*(1+xii(1))*(1-xii(2)*xii(2));
            N(7) = 0.5*(1-xii(1)*xii(1))*(1+xii(2));
            N(8) = 0.5*(1-xii(1))*(1-xii(2)*xii(2));
        end
        elseif (ndime == 3)
        if (nelnd == 4)
            N(1) = xii(1);
            N(2) = xii(2);
            N(3) = xii(3);
            N(4) = 1-xii(1)-xii(2)-xii(3);
        end
        if (nelnd == 10)
            N(1) = (2*xii(1)-1)*xii(1);
            N(2) = (2*xii(2)-1)*xii(2);
            N(3) = (2*xii(3)-1)*xii(3);
            N(4) = (2*(1-xii(1)-xii(2)-xii(3))-1)*(1-xii(1)-xii(2)-xii(3));
            N(5) = 4*xii(1)*xii(2);
            N(6) = 4*xii(2)*xii(3);
            N(7) = 4*xii(3)*xii(1);
            N(8) = 4*(1-xii(1)-xii(2)-xii(3))*xii(1);
            N(9) = 4*xii(2)*(1-xii(1)-xii(2)-xii(3));
            N(10) = 4*xii(3)*(1-xii(1)-xii(2)-xii(3));
        end
        if (nelnd == 8)
            N(1) = (1-xii(1))*(1-xii(2))*(1-xii(3))/8;
            N(2) = (1+xii(1))*(1-xii(2))*(1-xii(3))/8;
            N(3) = (1+xii(1))*(1+xii(2))*(1-xii(3))/8;
            N(4) = (1-xii(1))*(1+xii(2))*(1-xii(3))/8;
            N(5) = (1-xii(1))*(1-xii(2))*(1+xii(3))/8;
            N(6) = (1+xii(1))*(1-xii(2))*(1+xii(3))/8;
            N(7) = (1+xii(1))*(1+xii(2))*(1+xii(3))/8;
            N(8) = (1-xii(1))*(1+xii(2))*(1+xii(3))/8;
        end
        if (nelnd == 20)
            N(1) = (1-xii(1))*(1-xii(2))*(1-xii(3))*(-xii(1)-xii(2)-xii(3)-2)/8;
            N(2) = (1+xii(1))*(1-xii(2))*(1-xii(3))*(xii(1)-xii(2)-xii(3)-2)/8;
            N(3) = (1+xii(1))*(1+xii(2))*(1-xii(3))*(xii(1)+xii(2)-xii(3)-2)/8;
            N(4) = (1-xii(1))*(1+xii(2))*(1-xii(3))*(-xii(1)+xii(2)-xii(3)-2)/8;
            N(5) = (1-xii(1))*(1-xii(2))*(1+xii(3))*(-xii(1)-xii(2)+xii(3)-2)/8;
            N(6) = (1+xii(1))*(1-xii(2))*(1+xii(3))*(xii(1)-xii(2)+xii(3)-2)/8;
            N(7) = (1+xii(1))*(1+xii(2))*(1+xii(3))*(xii(1)+xii(2)+xii(3)-2)/8;
            N(8) = (1-xii(1))*(1+xii(2))*(1+xii(3))*(-xii(1)+xii(2)+xii(3)-2)/8;
            N(9) = (1-xii(1)*xii(1))*(1-xii(2))*(1-xii(3))/4;
            N(10) = (1+xii(1))*(1-xii(2)*xii(2))*(1-xii(3))/4;
            N(11) = (1-xii(1)*xii(1))*(1+xii(2))*(1-xii(3))/4;
            N(12) = (1-xii(1))*(1-xii(2)*xii(2))*(1-xii(3))/4;
            N(13) = (1-xii(1)*xii(1))*(1-xii(2))*(1+xii(3))/4;
            N(14) = (1+xii(1))*(1-xii(2)*xii(2))*(1+xii(3))/4;
            N(15) = (1-xii(1)*xii(1))*(1+xii(2))*(1+xii(3))/4;
            N(16) = (1-xii(1))*(1-xii(2)*xii(2))*(1+xii(3))/4;
            N(17) = (1-xii(1))*(1-xii(2))*(1-xii(3)*xii(3))/4;
            N(18) = (1+xii(1))*(1-xii(2))*(1-xii(3)*xii(3))/4;
            N(19) = (1+xii(1))*(1+xii(2))*(1-xii(3)*xii(3))/4;
            N(20) = (1-xii(1))*(1+xii(2))*(1-xii(3)*xii(3))/4;
        end
    end
end

function dNdxi = ShpFuncDeri(nelnd,ndime,xii)
    dNdxi = zeros(nelnd,ndime);
    if (ndime == 1)
        dNdxi(1,1) = 0.5;
        dNdxi(2,1) = -0.5;
    elseif (ndime == 2)
        if (nelnd == 3)
            dNdxi(1,1) = 1;
            dNdxi(2,2) = 1;
            dNdxi(3,1) = -1;
            dNdxi(3,2) = -1;
        end
        if (nelnd == 6)
            dNdxi(1,1) = 4*xii(1)-1;
            dNdxi(2,2) = 4*xii(2)-1;
            dNdxi(3,1) = -(4*(1-xii(1)-xii(2))-1);
            dNdxi(3,2) = -(4*(1-xii(1)-xii(2))-1);
            dNdxi(4,1) = 4*xii(2);
            dNdxi(4,2) = 4*xii(1);
            dNdxi(5,1) = -4*xii(2);
            dNdxi(5,2) = 4*(1-xii(1)-xii(2))-4*xii(2);
            dNdxi(6,1) = 4*(1-xii(1)-xii(2))-4*xii(1);
            dNdxi(6,2) = -4*xii(1);
        end
        if (nelnd == 4)
            dNdxi(1,1) = -0.25*(1-xii(2));
            dNdxi(1,2) = -0.25*(1-xii(1));
            dNdxi(2,1) = 0.25*(1-xii(2));
            dNdxi(2,2) = -0.25*(1+xii(1));
            dNdxi(3,1) = 0.25*(1+xii(2));
            dNdxi(3,2) = 0.25*(1+xii(1));
            dNdxi(4,1) = -0.25*(1+xii(2));
            dNdxi(4,2) = 0.25*(1-xii(1));
        end
        if (nelnd == 8)
            dNdxi(1,1) = 0.25*(1-xii(2))*(2*xii(1)+xii(2));
            dNdxi(1,2) = 0.25*(1-xii(1))*(xii(1)+2*xii(2));
            dNdxi(2,1) = 0.25*(1-xii(2))*(2*xii(1)-xii(2));
            dNdxi(2,2) = 0.25*(1+xii(1))*(2*xii(2)-xii(1));
            dNdxi(3,1) = 0.25*(1+xii(2))*(2*xii(1)+xii(2));
            dNdxi(3,2) = 0.25*(1+xii(1))*(2*xii(2)+xii(1));
            dNdxi(4,1) = 0.25*(1+xii(2))*(2*xii(1)-xii(2));
            dNdxi(4,2) = 0.25*(1-xii(1))*(2*xii(2)-xii(1));
            dNdxi(5,1) = -xii(1)*(1-xii(2));
            dNdxi(5,2) = -0.5*(1-xii(1)*xii(1));
            dNdxi(6,1) = 0.5*(1-xii(2)*xii(2));
            dNdxi(6,2) = -(1+xii(1))*xii(2);
            dNdxi(7,1) = -xii(1)*(1+xii(2));
            dNdxi(7,2) = 0.5*(1-xii(1)*xii(1));
            dNdxi(8,1) = -0.5*(1-xii(2)*xii(2));
            dNdxi(8,2) = -(1-xii(1))*xii(2);
        end
    elseif (ndime == 3)
        if (nelnd == 4)
            dNdxi(1,1) = 1;
            dNdxi(2,2) = 1;
            dNdxi(3,3) = 1;
            dNdxi(4,1) = -1;
            dNdxi(4,2) = -1;
            dNdxi(4,3) = -1;
        end
        if (nelnd == 10)
            dNdxi(1,1) = 4*xii(1)-1;
            dNdxi(2,2) = 4*xii(2)-1;
            dNdxi(3,3) = 4*xii(3)-1;
            dNdxi(4,1) = -(4*(1-xii(1)-xii(2)-xii(3))-1);
            dNdxi(4,2) = -(4*(1-xii(1)-xii(2)-xii(3))-1);
            dNdxi(4,3) = -(4*(1-xii(1)-xii(2)-xii(3))-1);
            dNdxi(5,1) = 4*xii(2);
            dNdxi(5,2) = 4*xii(1);
            dNdxi(6,2) = 4*xii(3);
            dNdxi(6,3) = 4*xii(2);
            dNdxi(7,1) = 4*xii(3);
            dNdxi(7,3) = 4*xii(1);
            dNdxi(8,1) = 4*(1-xii(1)-xii(2)-xii(3))-4*xii(1);
            dNdxi(8,2) = -4*xii(1);
            dNdxi(8,3) = -4*xii(1);
            dNdxi(9,1) = -4*xii(2);
            dNdxi(9,2) = 4*(1-xii(1)-xii(2)-xii(3))-4*xii(2);
            dNdxi(9,3) = -4*xii(2);
            dNdxi(10,1) = -4*xii(3);
            dNdxi(10,2) = -4*xii(3);
            dNdxi(10,3) = 4*(1-xii(1)-xii(2)-xii(3))-4*xii(3);
        end
        if (nelnd == 8)
            dNdxi(1,1) = -(1-xii(2))*(1-xii(3))/8;
            dNdxi(1,2) = -(1-xii(1))*(1-xii(3))/8;
            dNdxi(1,3) = -(1-xii(1))*(1-xii(2))/8;
            dNdxi(2,1) = (1-xii(2))*(1-xii(3))/8;
            dNdxi(2,2) = -(1+xii(1))*(1-xii(3))/8;
            dNdxi(2,3) = -(1+xii(1))*(1-xii(2))/8;
            dNdxi(3,1) = (1+xii(2))*(1-xii(3))/8;
            dNdxi(3,2) = (1+xii(1))*(1-xii(3))/8;
            dNdxi(3,3) = -(1+xii(1))*(1+xii(2))/8;
            dNdxi(4,1) = -(1+xii(2))*(1-xii(3))/8;
            dNdxi(4,2) = (1-xii(1))*(1-xii(3))/8;
            dNdxi(4,3) = -(1-xii(1))*(1+xii(2))/8;
            dNdxi(5,1) = -(1-xii(2))*(1+xii(3))/8;
            dNdxi(5,2) = -(1-xii(1))*(1+xii(3))/8;
            dNdxi(5,3) = (1-xii(1))*(1-xii(2))/8;
            dNdxi(6,1) = (1-xii(2))*(1+xii(3))/8;
            dNdxi(6,2) = -(1+xii(1))*(1+xii(3))/8;
            dNdxi(6,3) = (1+xii(1))*(1-xii(2))/8;
            dNdxi(7,1) = (1+xii(2))*(1+xii(3))/8;
            dNdxi(7,2) = (1+xii(1))*(1+xii(3))/8;
            dNdxi(7,3) = (1+xii(1))*(1+xii(2))/8;
            dNdxi(8,1) = -(1+xii(2))*(1+xii(3))/8;
            dNdxi(8,2) = (1-xii(1))*(1+xii(3))/8;
            dNdxi(8,3) = (1-xii(1))*(1+xii(2))/8;
        end
        if (nelnd == 20)
            dNdxi(1,1) = (1-xii(2))*(1-xii(3))*(2*xii(1)+xii(2)+xii(3)+1)/8;
            dNdxi(1,2) = (1-xii(1))*(1-xii(3))*(xii(1)+2*xii(2)+xii(3)+1)/8;
            dNdxi(1,3) = (1-xii(1))*(1-xii(2))*(xii(1)+xii(2)+2*xii(3)+1)/8;
            dNdxi(2,1) = (1-xii(2))*(1-xii(3))*(2*xii(1)-xii(2)-xii(3)-1)/8;
            dNdxi(2,2) = (1+xii(1))*(1-xii(3))*(-xii(1)+2*xii(2)+xii(3)+1)/8;
            dNdxi(2,3) = (1+xii(1))*(1-xii(2))*(-xii(1)+xii(2)+2*xii(3)+1)/8;
            dNdxi(3,1) = (1+xii(2))*(1-xii(3))*(2*xii(1)+xii(2)-xii(3)-1)/8;
            dNdxi(3,2) = (1+xii(1))*(1-xii(3))*(xii(1)+2*xii(2)-xii(3)-1)/8;
            dNdxi(3,3) = (1+xii(1))*(1+xii(2))*(-xii(1)-xii(2)+2*xii(3)+1)/8;
            dNdxi(4,1) = (1+xii(2))*(1-xii(3))*(2*xii(1)-xii(2)+xii(3)+1)/8;
            dNdxi(4,2) = (1-xii(1))*(1-xii(3))*(-xii(1)+2*xii(2)-xii(3)-1)/8;
            dNdxi(4,3) = (1-xii(1))*(1+xii(2))*(xii(1)-xii(2)+2*xii(3)+1)/8;
            dNdxi(5,1) = (1-xii(2))*(1+xii(3))*(2*xii(1)+xii(2)-xii(3)+1)/8;
            dNdxi(5,2) = (1-xii(1))*(1+xii(3))*(xii(1)+2*xii(2)-xii(3)+1)/8;
            dNdxi(5,3) = (1-xii(1))*(1-xii(2))*(-xii(1)-xii(2)+2*xii(3)-1)/8;
            dNdxi(6,1) = (1-xii(2))*(1+xii(3))*(2*xii(1)-xii(2)+xii(3)-1)/8;
            dNdxi(6,2) = (1+xii(1))*(1+xii(3))*(-xii(1)+2*xii(2)-xii(3)+1)/8;
            dNdxi(6,3) = (1+xii(1))*(1-xii(2))*(xii(1)-xii(2)+2*xii(3)-1)/8;
            dNdxi(7,1) = (1+xii(2))*(1+xii(3))*(2*xii(1)+xii(2)+xii(3)-1)/8;
            dNdxi(7,2) = (1+xii(1))*(1+xii(3))*(xii(1)+2*xii(2)+xii(3)-1)/8;
            dNdxi(7,3) = (1+xii(1))*(1+xii(2))*(xii(1)+xii(2)+2*xii(3)-1)/8;
            dNdxi(8,1) = (1+xii(2))*(1+xii(3))*(2*xii(1)-xii(2)-xii(3)+1)/8;
            dNdxi(8,2) = (1-xii(1))*(1+xii(3))*(-xii(1)+2*xii(2)+xii(3)-1)/8;
            dNdxi(8,3) = (1-xii(1))*(1+xii(2))*(-xii(1)+xii(2)+2*xii(3)-1)/8;
            dNdxi(9,1) = -0.5*xii(1)*(1-xii(2))*(1-xii(3));
            dNdxi(9,2) = -0.25*(1-xii(1)*xii(1))*(1-xii(3));
            dNdxi(9,3) = -0.25*(1-xii(1)*xii(1))*(1-xii(2));
            dNdxi(10,1) = 0.25*(1-xii(2)*xii(2))*(1-xii(3));
            dNdxi(10,2) = -0.5*(1+xii(1))*xii(2)*(1-xii(3));
            dNdxi(10,3) = -0.25*(1+xii(1))*(1-xii(2)*xii(2));
            dNdxi(11,1) = -0.5*xii(1)*(1+xii(2))*(1-xii(3));
            dNdxi(11,2) = 0.25*(1-xii(1)*xii(1))*(1-xii(3));
            dNdxi(11,3) = -0.25*(1-xii(1)*xii(1))*(1+xii(2));
            dNdxi(12,1) = -0.25*(1-xii(2)*xii(2))*(1-xii(3));
            dNdxi(12,2) = -0.5*(1-xii(1))*xii(2)*(1-xii(3));
            dNdxi(12,3) = -0.25*(1-xii(1))*(1-xii(2)*xii(2));
            dNdxi(13,1) = -0.5*xii(1)*(1-xii(2))*(1+xii(3));
            dNdxi(13,2) = -0.25*(1-xii(1)*xii(1))*(1+xii(3));
            dNdxi(13,3) = 0.25*(1-xii(1)*xii(1))*(1-xii(2));
            dNdxi(14,1) = 0.25*(1-xii(2)*xii(2))*(1+xii(3));
            dNdxi(14,2) = -0.5*(1+xii(1))*xii(2)*(1+xii(3));
            dNdxi(14,3) = 0.25*(1+xii(1))*(1-xii(2)*xii(2));
            dNdxi(15,1) = -0.5*xii(1)*(1+xii(2))*(1+xii(3));
            dNdxi(15,2) = 0.25*(1-xii(1)*xii(1))*(1+xii(3));
            dNdxi(15,3) = 0.25*(1-xii(1)*xii(1))*(1+xii(2));
            dNdxi(16,1) = -0.25*(1-xii(2)*xii(2))*(1+xii(3));
            dNdxi(16,2) = -0.5*(1-xii(1))*xii(2)*(1+xii(3));
            dNdxi(16,3) = 0.25*(1-xii(1))*(1-xii(2)*xii(2));
            dNdxi(17,1) = -0.25*(1-xii(2))*(1-xii(3)*xii(3));
            dNdxi(17,2) = -0.25*(1-xii(1))*(1-xii(3)*xii(3));
            dNdxi(17,3) = -0.5*(1-xii(1))*(1-xii(2))*xii(3);
            dNdxi(18,1) = 0.25*(1-xii(2))*(1-xii(3)*xii(3));
            dNdxi(18,2) = -0.25*(1+xii(1))*(1-xii(3)*xii(3));
            dNdxi(18,3) = -0.5*(1+xii(1))*(1-xii(2))*xii(3);
            dNdxi(19,1) = 0.25*(1+xii(2))*(1-xii(3)*xii(3));
            dNdxi(19,2) = 0.25*(1+xii(1))*(1-xii(3)*xii(3));
            dNdxi(19,3) = -0.5*(1+xii(1))*(1+xii(2))*xii(3);
            dNdxi(20,1) = -0.25*(1+xii(2))*(1-xii(3)*xii(3));
            dNdxi(20,2) = 0.25*(1-xii(1))*(1-xii(3)*xii(3));
            dNdxi(20,3) = -0.5*(1-xii(1))*(1+xii(2))*xii(3);
        end
    end
end



function kglob = GlobStif(ndime,nnode,nelem,nelnd,mate,coor,conn)
    kglob = zeros(ndime*nnode,ndime*nnode);
    for j = 1:nelem
        kel = ElemStif(j,ndime,nelnd,coor,conn,mate);
        for a = 1:nelnd
            for i = 1:ndime
                for b = 1:nelnd
                    for k = 1:ndime
                        ir = ndime*(conn(a,j)-1)+i;
                        ic = ndime*(conn(b,j)-1)+k;
                        kglob(ir,ic) = kglob(ir,ic)+kel(ndime*(a-1)+i,ndime*(b-1)+k);
                    end
                end
            end
        end
    end
end

function B = ElemB(iel,coor,conn)
    x1a = coor(1,conn(1,iel));
    x2a = coor(2,conn(1,iel));
    x1b = coor(1,conn(2,iel));
    x2b = coor(2,conn(2,iel));
    x1c = coor(1,conn(3,iel));
    x2c = coor(2,conn(3,iel));
    B = zeros(3,6);
    B(1,1) = -(x2c-x2b) / ((x2a-x2b)*(x1c-x1b) - (x1a-x1b)*(x2c-x2b));
    B(1,2) = 0;
    B(1,3) = -(x2a-x2c) / ((x2b-x2c)*(x1a-x1c) - (x1b-x1c)*(x2a-x2c));
    B(1,4) = 0;
    B(1,5) = -(x2b-x2a) / ((x2c-x2a)*(x1b-x1a) - (x1c-x1a)*(x2b-x2a));
    B(1,6) = 0;
    B(2,1) = 0;
    B(2,2) = (x1c-x1b) / ((x2a-x2b)*(x1c-x1b) - (x1a-x1b)*(x2c-x2b));
    B(2,3) = 0;
    B(2,4) = (x1a-x1c) / ((x2b-x2c)*(x1a-x1c) - (x1b-x1c)*(x2a-x2c));
    B(2,5) = 0;
    B(2,6) = (x1b-x1a) / ((x2c-x2a)*(x1b-x1a) - (x1c-x1a)*(x2b-x2a));
    B(3,1) = (x1c-x1b) / ((x2a-x2b)*(x1c-x1b) - (x1a-x1b)*(x2c-x2b));
    B(3,2) = -(x2c-x2b) / ((x2a-x2b)*(x1c-x1b) - (x1a-x1b)*(x2c-x2b));
    B(3,3) = (x1a-x1c) / ((x2b-x2c)*(x1a-x1c) - (x1b-x1c)*(x2a-x2c));
    B(3,4) = -(x2a-x2c) / ((x2b-x2c)*(x1a-x1c) - (x1b-x1c)*(x2a-x2c));
    B(3,5) = (x1b-x1a) / ((x2c-x2a)*(x1b-x1a) - (x1c-x1a)*(x2b-x2a));
    B(3,6) = -(x2b-x2a) / ((x2c-x2a)*(x1b-x1a) - (x1c-x1a)*(x2b-x2a));
end

function D = ElemD(mate)
    if(mate(1) == 1)
        D = [1-mate(3) mate(3) 0; mate(3) 1-mate(3) 0; 0 0 (1-2*mate(3))/2];
        D = D*mate(2)/(1+mate(3))/(1-2*mate(3));
    else
        D = [1 mate(3) 0; mate(3) 1 0; 0 0 (1-mate(3))/2];
        D = D*mate(2)/(1-mate(3)*mate(3));
    end
end


function mel = ElemMass(iel,ndime,nelnd,coor,conn,mate)
    mel = zeros(ndime*nelnd,ndime*nelnd);
    coorie = zeros(ndime,nelnd);
    rho = mate(4);
    xii = zeros(ndime,1);
    dxdxi = zeros(ndime,ndime);
    M = numIntegPt(ndime,nelnd);
    xi = IntegPt(ndime,nelnd,M);
    w = integWt(ndime,nelnd,M);
    for a = 1:nelnd
        for i = 1:ndime
            coorie(i,a) = coor(i,conn(a,iel));
        end
    end
    for im = 1:M
        for i = 1:ndime
            xii(i) = xi(i,im);
        end
        N = ShpFunc(nelnd,ndime,xii);
        dNdxi = ShpFuncDeri(nelnd,ndime,xii);
        dxdxi(:) = 0;
        for i = 1:ndime
            for j = 1:ndime
                for a = 1:nelnd
                    dxdxi(i,j) = dxdxi(i,j)+coorie(i,a)*dNdxi(a,j);
                end
            end
        end
        jcb = det(dxdxi);
        for a = 1:nelnd
            for b = 1:nelnd
                for i = 1:ndime
                    ir = ndime*(a-1)+i;
                    ic = ndime*(b-1)+i;
                    mel(ir,ic)=mel(ir,ic)+rho*N(b)*N(a)*w(im)*jcb;
                end
            end
        end
    end
end

function mglob = GlobMass(ndime,nnode,nelem,nelnd,mate,coor,conn)
    mglob = zeros(ndime*nnode,ndime*nnode);
    for j = 1:nelem
        mel = ElemMass(j,ndime,nelnd,coor,conn,mate);
        for a = 1:nelnd
            for i = 1:ndime
                for b = 1:nelnd
                    for k = 1:ndime
                        ir = ndime*(conn(a,j)-1)+i;
                        ic = ndime*(conn(b,j)-1)+k;
                        mglob(ir,ic) = mglob(ir,ic) + mel(ndime*(a-1)+i,ndime*(b-1)+k);
                    end
                end
            end
        end
    end
end