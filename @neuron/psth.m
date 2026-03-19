function [R,t,E,pmat,RR_ind,Rstd] = psth_var_sig3(data,varargin)

D=padNaN(data); % create a zero padded data matrix from input structural array
D=D';

%input parsing

parser=inputParser;

default_sig=0.05;
default_T=[min(D(:,1)),max(max(D))];
default_binwidth=0.01;
default_err=2;
valid_err=0:2;
check_err=@(x) ismember(x,valid_err);
default_trialtype=ones(size(data,1),1);
default_N=0;
default_kernel_name='half-gaussian';
valid_kernel_name={'half-gaussian','gaussian','alpha'};
check_kernel_name=@(x) any(validatestring(x,valid_kernel_name));

addRequired(parser,'data');
addParameter(parser,'sig',default_sig)
addParameter(parser,'T',default_T);
addParameter(parser,'binwidth',default_binwidth);
addParameter(parser,'err',default_err,check_err);
addParameter(parser,'trialtype',default_trialtype);
addParameter(parser,'N',default_N);
addParameter(parser,'kernel_name',default_kernel_name,check_kernel_name);
parser.KeepUnmatched=true;

parse(parser,data,varargin{:})

default_bound=repmat(parser.Results.T,size(data,1),1);
addParameter(parser,'bound',default_bound);
parser.KeepUnmatched=false;
parse(parser,data,varargin{:})

%extract inputs
names = fieldnames(parser.Results);
for i=1:length(names)
    eval([names{i} '=parser.Results.' names{i} ';']);
end

NT = length(D(:,1));
if NT < 4 && err == 2
    disp('Using Poisson errorbars as number of trials is too small for bootstrap')
    err = 1;
end

tedges=((T(1)-binwidth/2):binwidth:(T(2)+binwidth/2)); %spike count bins edges
t=T(1):binwidth:T(2); %bin centers


RR = NaN*ones(NT,length(t)); %define matrix of trial-wise firing rate
f = 1/(2*sig^2); %for gaussian or half-gaussian kernel;
alpha=1/sig; %for alpha kernel

zerobin=discretize(0,t);
if strcmp(kernel_name,'half-gaussian')
%     kernel=[zeros(1,discretize(0,t)-1),2*1/sqrt(2*pi*sig^2)*exp(-f*t(discretize(0,t):end).^2)];
    kernel=[zeros(1,discretize(t(ceil(length(t)/2)),t)-1),2*1/sqrt(2*pi*sig^2)*exp(-f*t(zerobin:(zerobin+ceil(length(t)/2)-1)).^2)];
elseif strcmp(kernel_name,'gaussian')
%     kernel=1/sqrt(2*pi*sig^2)*exp(-f*t.^2);
    kernel=[fliplr(1/sqrt(2*pi*sig^2)*exp(-f*t(zerobin+1:(zerobin+ceil(length(t)/2)-1)).^2)),1/sqrt(2*pi*sig^2)*exp(-f*t(zerobin:(zerobin+ceil(length(t)/2)-1)).^2)];
elseif strcmp(kernel_name,'alpha')
    kernel=[zeros(1,discretize(t(ceil(length(t)/2)),t)-1),alpha^2.*t(zerobin:(zerobin+ceil(length(t)/2)-1)).*exp(-alpha*t(zerobin:(zerobin+ceil(length(t)/2)-1)))];
end

%D(bsxfun(@lt,D,bound(:,1)) | bsxfun(@gt,D,bound(:,2)))=NaN;
bound_disc=discretize(bound,tedges);
bound_disc(bound<t(1))=1;
bound_disc(bound>t(end))=length(t);
for n=1:NT %for each trial count the spikes in each bin and convlve with the kernel
    counts=histcounts(D(n,:),tedges(bound_disc(n,1):bound_disc(n,2)+1));
    normvec=conv(ones(1,length(counts)),kernel*binwidth,'same');
    %counts(1:bound_disc(n,1))=0;
    %counts(bound_disc(n,2):end)=0;
    RR(n,bound_disc(n,1):bound_disc(n,2))=conv(counts,kernel,'same')./normvec;
end
%RR(bsxfun(@lt,t,bound(:,1)) | bsxfun(@gt,t,bound(:,2)))=NaN; %set bins outside of bounds to be NaN

types=unique(trialtype); %what types of trials are there
R=zeros(length(types),size(RR,2)); %matrix of mean firing rates for each trial type
if NT > 1
    for ii=1:length(types)
        R(ii,:) = mean(RR(trialtype==types(ii),:),'omitnan');
    end
else
    for ii=1:length(types)
        R(ii,:) = RR;
    end
end

for ii=1:length(types)
    RR_ind{ii}=RR(trialtype==types(ii),:);
end

E = zeros(length(types),length(R));
for ii=1:length(types)
    NTvar=sum(~isnan(RR(trialtype==types(ii),:)));
    err1=NTvar<4;
    RR_type=RR_ind{ii};
    NT_type=nnz(trialtype==types(ii));
    
    if err == 1
        E(ii,:) = sqrt(R(ii,:)./(2*sig*sqrt(pi).*NTvar));
    elseif err == 2
        Nboot = 10;
        mE = 0;
        sE = 0;
        for b=1:Nboot
            indx = floor(NT_type*rand(1,NT_type)) + 1;
            mtmp = mean(RR_type(indx,~err1),'omitnan');
            mE = mE + mtmp;
            sE = sE + mtmp.^2;
        end
        E(ii,~err1) = sqrt((sE/Nboot - mE.^2/Nboot^2));
        E(ii,err1) = sqrt(R(ii,err1)./(2*sig*sqrt(pi).*NTvar(err1)));
    end
end

if N==0
    pmat=[];
elseif N>0
    bound_disc=discretize(bound,tedges);
    bound_disc(bound<t(1))=1;
    bound_disc(bound>t(end))=length(t);

    sigbounds=round(median(bound_disc));
    
    fr1=NaN*ones(1,sigbounds(2)-sigbounds(1)+1);
    fr2=fr1;
    
    fr1=R(comp(1),sigbounds(1):sigbounds(2));
    fr2=R(comp(2),sigbounds(1):sigbounds(2));
    
    n1=nnz(trialtype==types(comp(1)));
    n2=nnz(trialtype==types(comp(2)));
    n=n1+n2;
    
    alltrials=1:n;
    
    N2=N;
    
    randfr1=zeros(N,length(fr1));
    randfr2=randfr1;
    
    RR=RR(trialtype==types(comp(1)) | trialtype==types(comp(2)),:);
    
    for ii=1:N
        randtrials1=randperm(n,n1);
        randtrials2=find(~ismember(alltrials,randtrials1));
        
        randfr1(ii,:)=mean(RR(randtrials1,sigbounds(1):sigbounds(2)),'omitnan');
        randfr2(ii,:)=mean(RR(randtrials2,sigbounds(1):sigbounds(2)),'omitnan');
    end
    
    iter=randperm(N,N2);
    
    frdiff=fr2-fr1;
    
    randfrdiff=randfr2-randfr1;
    randfrdiffsort=sort(randfrdiff,'ascend');
    
    poscomp=randfrdiffsort(round((1-p)*N),:);
    negcomp=randfrdiffsort(round(p*N),:);
    
    sig_ind_pos=frdiff>poscomp & frdiff>0;
    sig_ind_neg=frdiff<negcomp & frdiff<0;
    
    clusts_pos=regionprops(sig_ind_pos,'PixelList');
    clusts_neg=regionprops(sig_ind_neg,'PixelList');
    
    clusts=[clusts_pos;clusts_neg];
    
    z=(frdiff-mean(randfrdiff))./std(randfrdiff);
    zrand=bsxfun(@times, bsxfun(@minus, randfrdiff, mean(randfrdiff)), 1./std(randfrdiff));
    
    %frall=mean(RR(:,sigbounds(1):sigbounds(2)),'omitnan');
    %stdall=std(RR(:,sigbounds(1):sigbounds(2)),'omitnan');
    %z=(frdiff-frall)./stdall;
    %zrand=bsxfun(@times, bsxfun(@minus, randfrdiff, frall), 1./stdall);
    
    zclust=zeros(1,length(clusts));
    clustscell=cell(length(clusts),1);
    for ii=1:length(clusts)
        zclust(ii)=sum(arrayfun(@(x) z(x),clusts(ii).PixelList(:,1)));
        clustscell{ii}=clusts(ii).PixelList(:,1);
    end
    
    sig_ind_pos_rand=bsxfun(@gt,randfrdiff,poscomp) & randfrdiff>0;
    sig_ind_neg_rand=bsxfun(@lt,randfrdiff,negcomp) & randfrdiff<0;
    
    zclustrandmax=zeros(1,N2);
    
    for j=1:N2
        randfrdifftemp=randfrdiff(iter(j),:);
        
        clusts_pos_rand=regionprops(sig_ind_pos_rand(iter(j),:),'PixelList');
        clusts_neg_rand=regionprops(sig_ind_neg_rand(iter(j),:),'PixelList');
        
        clusts_rand=[clusts_pos_rand;clusts_neg_rand];
        
        if ~isempty(clusts_rand)
            zclustrand=zeros(1,length(clusts_rand));
            for ii=1:length(clusts_rand)
                zclustrand(ii)=sum(arrayfun(@(x) zrand(x),clusts_rand(ii).PixelList(:,1)));
            end
            zclustrandmax(j)=max(abs(zclustrand));
        else
            zclustrandmax(j)=0;
        end
        
    end
    
    pclust=1-sum(bsxfun(@gt,abs(zclust)',zclustrandmax),2)/N2;
    pmat=NaN.*ones(1,size(RR,2));
    
    for ii=1:length(pclust)
        pmat(clusts(ii).PixelList(:,1)+sigbounds(1)-1)=pclust(ii);
    end
    
end
%bounds,sig,T,binwidth,err,type,N,p,comp)

