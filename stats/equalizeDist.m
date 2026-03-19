function [xnew,ynew,xind,yind]=equalizeDist(x,y,niter,lambda)
    
    %Resample from distributions x and y to equalize the means of the
    %distributions. Paired samples are chosen from x and y probabilities
    %depending on the absolute value of the differnece between the two
    %(using softmax). Then the size of the distributions is made to match
    %the original. niter is the number of times to resample.
    
    % Convert inputs to columns vectors
    if isrow(x)
        x=x';
    end
    if isrow(y)
        y=y';
    end
    
    % Absolute value of differnece
    if isvector(x)
        pairdiff=abs(x-y');
        pairdiff=pairdiff./range(pairdiff,'all');
    elseif ismatrix(x)
%         pairdiff=(1-corr(x,y,'Rows','pairwise'))/2;
%         
%         xmax=max(x)';
%         ymax=max(y);
%         pairdiff2=abs(xmax-ymax);
%         pairdiff2=pairdiff2./range(pairdiff2,'all');
%         
%         pairdiff=(pairdiff+pairdiff2)/2;
        
%         pairdiff=pdist2(x',y');
        pairdiff=squeeze(mean((x-permute(y,[1,3,2])).^2,'omitnan'));
%         pairdiff=pairdiff./range(pairdiff,'all');
    end
    
    % Convert to probabiltiy of resampling each pair of values from x and
    % y. Use the negative magnitude of the difference as the relative
    % probability. Convert to actual probability using softmax.
    ppair=exp(-lambda*pairdiff)./sum(exp(-lambda*pairdiff),'all');
    
    % Size of the distrubutions and which one is larger.
    n=size(ppair);
    [N,bigdist]=max(n);
    
    % Cumulative distribution to allow us to draw randomly from the
    % probabilities.
    paircdf=[0;cumsum(ppair(:))];
    p=rand(N,niter); % Generate the random numebers
    
    % Use random numbers to generate sampling index.
    % Convert the index to subscripts which become the sampling indices of
    % each distribution.
    [xind,yind]=ind2sub(n,discretize(p,paircdf));
    
    % Subsample the smaller of the distributions.
    if bigdist==1
        if niter>1
            randinds=zeros(n(2),niter);
            for i=1:niter
                randinds(:,i)=randperm(N,n(2));
            end
            randinds=sub2ind([N,niter],randinds(:),repelem((1:niter)',n(2)));
            yind=reshape(yind(randinds),n(2),niter);
        else
            yind=yind(randperm(N,n(2)));
        end
    else
        if niter>1
            % Pre-allocate matrix of subsampling indices
            randinds=zeros(n(1),niter);
            for i=1:niter
                randinds(:,i)=randperm(N,n(1)); % Subsampling indices (rows)
            end
            % Convert rows and columns to linear index
            randinds=sub2ind([N,niter],randinds(:),repelem((1:niter)',n(1)));
            % Subsample
            xind=reshape(xind(randinds),n(1),niter);
        else
            xind=xind(randperm(N,n(1)));
        end
    end
    % Sample the data
    if isvector(x)
        xnew=x(xind);
        ynew=y(yind);
    elseif ismatrix(x)
        xnew=reshape(x(:,xind),size(x,1),size(x,2),niter);
        ynew=reshape(y(:,yind),size(y,1),size(y,2),niter);
    end
    
end