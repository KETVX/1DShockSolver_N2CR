function molf=Boltzmann_allocation(T,englevels)
    kb= 1.380649e-23; % J⋅Hz^−1
    NA=6.02214076e23;
    englevels(:,1)=englevels(:,1)*(1/NA);
    status=englevels(:,2).*exp(-englevels(:,1)./kb./T);
    Q=sum(status);
    molf=status./Q;

end
