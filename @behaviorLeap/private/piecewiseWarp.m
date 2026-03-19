function [W,omega] = piecewiseWarp(t,T,omega)

% N=size(alpha,2);
% nknots=size(alpha,1);
% slope=diff(beta)./diff(alpha);
% tnorm=(t-1)./(T-1);
% tbins=arrayfun(@(x) discretize(tnorm,alpha(:,x)),1:N,'uniformoutput',false);
% tbins=horzcat(tbins{:});
% omega=arrayfun(@(y) arrayfun(@(x) beta(x,y) + slope(x,y)*(tnorm(tbins(:,y)==x)-alpha(x,y)),1:(nknots-1),'uniformoutput',false),1:N,'uniformoutput',false);
% omega=cellfun(@(x) vertcat(x{:}),omega,'UniformOutput',false);
% omega=horzcat(omega{:});

% omega=beta(1,:)+(t-1)./(T-1).*diff(beta,1,1);
omega=max(min(omega,1),0);
omega=1+(T-1).*omega;

ceilomega=ceil(omega);
integerInd=ceilomega==omega;
nInts=nnz(integerInd);
nInterp=size(omega,2)*T-nInts;

col=zeros(nInterp*2+nInts,1);
ceilOmegaInterp=ceilomega(~integerInd);
omegaInteger=omega(integerInd);

col(1:nInterp)=ceilOmegaInterp;
col((nInterp+1):(2*nInterp))=ceilOmegaInterp-1;
col((nInterp*2+1):end)=omegaInteger;


omegaInt=zeros(nInterp*2+nInts,1);
omegaCeilDiff=ceilOmegaInterp-omega(~integerInd);
omegaInt(1:nInterp)=1-omegaCeilDiff;
omegaInt((nInterp+1):(2*nInterp))=omegaCeilDiff;
omegaInt((nInterp*2+1):end)=1;

omegaInt(col>T)=1;
col(col>T)=T;
omegaInt(col<1)=1;

col(col<1)=1;

row=zeros(nInterp*2+nInts,1);
% row(1:nInterp)=t(~integerInd);
% row((nInterp+1):(2*nInterp))=t(~integerInd);
% row((nInterp*2+1):end)=t(integerInd);
rowInterp=arrayfun(@(x) t(~integerInd(:,x))+(x-1)*T,1:size(omega,2),'uniformoutput',false);
rowInterp=vertcat(rowInterp{:});
row(1:nInterp)=rowInterp;
row((nInterp+1):(2*nInterp))=rowInterp;
rowInt=arrayfun(@(x) t(integerInd(:,x))+(x-1)*T,1:size(omega,2),'uniformoutput',false);
rowInt=vertcat(rowInt{:});
row((nInterp*2+1):end)=rowInt;


% W=sparse(row,col,omegaInt,T,T);
W=sparse(row,col,omegaInt,size(omega,2)*T,T);
