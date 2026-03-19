function r = cossim(x1,x2)
   
    x2=pagetranspose(x2);
    
    r=pagemtimes(x1,x2)./sqrt(vecnorm(x1,2,2).^2.*vecnorm(x2,2,1).^2);
    
    
end