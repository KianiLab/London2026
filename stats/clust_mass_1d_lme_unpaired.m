function [hmat,pout,clusts,Fstat,Fstatrand]=clust_mass_1d_lme_unpaired(RR,p,pclust,Niter)
    
RRdims=size(RR);
Ntimes=RRdims(end-1);
Ntrialsmax=RRdims(end);
Ngroups=RRdims(1:end-2);
RRdims2=[Ngroups,Ntrialsmax];

groupInd=zeros(prod(RRdims2),length(Ngroups));
for j=1:length(Ngroups)
    reshapeDim=ones(1,max(length(Ngroups),2));
    reshapeDim(j)=Ngroups(j);
    repmatDim=[Ngroups,Ntrialsmax];
    repmatDim(j)=1;
    %1:Ngroups(j) repeated along all the other dimensions and then reshaped
    %into a column
    groupInd(:,j)=reshape(repmat(reshape(1:Ngroups(j),reshapeDim),repmatDim),[],1);
end

%construct a column representing the trial index of each row
reshapeDim=[ones(1,length(Ngroups)),Ntrialsmax];
repmatDim=[Ngroups,1];
trialInd=reshape(repmat(reshape(1:Ntrialsmax,reshapeDim),repmatDim),[],1);

ds=struct;
ds.RR=reshape(permute(RR,[length(RRdims)-1,1:length(Ngroups),length(RRdims)]),Ntimes,[])';
[~,leastnansind]=max(sum(~isnan(ds.RR)));
groupString=char();
if ~isequaln(Ngroups,1)
    for j=1:length(Ngroups)
        ds.(['Group',num2str(j)])=nominal(groupInd(:,j));
        groupString=[groupString,'Group',num2str(j),' + '];
    end
end
groupString=groupString(1:end-3);

if length(Ngroups)>1
    pairs=nchoosek(1:length(Ngroups),2);
    intString=join(join(join(cat(3,repmat("Group",size(pairs)),string(pairs)),'',3),':',2),' + ');
    intString=char(join([intString," + "],''));
else
    intString='';
end
intString=intString(1:end-3);

if length(Ngroups)>1
    fullForm=['RR ~ 1 + ',groupString,' + ',intString];
else
    fullForm=['RR ~ 1 + ',groupString];
end

varNames=fieldnames(ds);

%Process the formula (built-in function Stats toolbox)
form = classreg.regr.LinearMixedFormula(fullForm,varNames);

%Form design table to be used to create design matrices by built-in
%functions
vars=arrayfun(@(x) ds.(varNames{x})(:,1,1),1:length(varNames),'uniformOutput',false);
N=size(ds.(varNames{1}),1);
designTable=table(vars{:},'VariableNames',varNames);

%Determine which variables are categorical and what their levels are
IsCategorical=~cellfun(@isnumeric,vars);

CatLevels=cell(length(IsCategorical),1);
CatLevels(IsCategorical)=varfun(@(x) unique(x)',designTable(:,IsCategorical),'OutputFormat','cell');

[Xfull,~,~,XCols2Terms]=classreg.regr.modelutils.designmatrix(designTable,...
'Model',form.FELinearFormula.Terms,'DummyVarCoding','effects','CategoricalVars',IsCategorical,...
'CategoricalLevels',CatLevels);

ssE_full=shuffleF_unpaired(Xfull,ds.RR,(1:size(ds.RR,1))',leastnansind);
n=sum(~isnan(ds.RR));
p_full=length(XCols2Terms);

termstocalcF=unique(XCols2Terms); %There may be multiple columns for each effect
termstocalcF(1)=[]; %We don't calculate F for the intercept
factorNames={form.FELinearFormula.TermNames{termstocalcF}};
factors=logical(form.FELinearFormula.Terms);


ssE_reduced=NaN(length(termstocalcF),Ntimes);
p_reduced=zeros(length(termstocalcF),1);

ssE_full_rand=NaN(Niter,Ntimes,length(termstocalcF));
ssE_reduced_rand=NaN(Niter,Ntimes,length(termstocalcF));
p_full_rand=zeros(1,1,length(termstocalcF));
for j=1:length(termstocalcF)

    Xreduced=Xfull(:,XCols2Terms~=termstocalcF(j));
    [ssE_reduced(j,:),betaReduced,pred,subsetiter]=shuffleF_unpaired(Xreduced,ds.RR,(1:size(ds.RR,1))',leastnansind);
    p_reduced(j)=nnz(XCols2Terms~=(j+1));
    
    RRreduced=ds.RR-pred;
    
    groups=find(factors(termstocalcF(j),2:(length(Ngroups)+1))); %Which  group or groups we are working with, the first columns in factors are the categorical main effects
    
    if length(groups)==length(Ngroups)
        [~,perm]=sort(rand(nnz(subsetiter),Niter)); %This is a generalization of randperm. Shuffled orders.
    else
        
        if length(groups)>1
            %If this an interaction effect, we have to shuffle across
            %multiple effects.
            groupInds=arrayfun(@(x) 1:x,Ngroups(groups),'UniformOutput',false);
            permsN=cell(1,length(groups));
            [permsN{:}]=ndgrid(groupInds{:});
            %This variable allows us to convert the single permutation
            %index into subscripts for each effect.
        end
        nInds=prod(Ngroups(groups)); %The number of subscripts we are shuffling. Interaction effects mean multiplicatively increasing numbers of subscripts.
        
        
        subsiter=groupInd(subsetiter,:); %group IDs of non-NaN values
        perm=zeros(nnz(subsetiter),Niter); %pre-allocated matrix for re-ordering
        
        %Shuffle subscripts while keeping orthogonal group IDs constant. First
        %select which groups we are not shuffling.
        groupsConstLog=~ismember(1:length(Ngroups),groups);
        ngroupsConst=nnz(groupsConstLog);
        
        %Now we generate the list of all combinations of non-shuffled groups.
        groupIndsSub=arrayfun(@(x) 1:x,Ngroups(groupsConstLog),'UniformOutput',false);
        permsN=cell(1,ngroupsConst);
        [permsN{:}]=ndgrid(groupIndsSub{:});
        
        groupsConst=reshape(permute(cat(ngroupsConst+1,permsN{:}),(ngroupsConst+1):-1:1),ngroupsConst,[])';
        
        %Find all the indices associated with each combination of non-shuffled
        %groups. Generate shuffled indices for these and stor them in perm.
        for i=1:size(groupsConst,1)
            inds=find(all(subsiter(:,groupsConstLog)==groupsConst(i,:),2)); %Indices to shuffle
            nInds=length(inds);
            if nInds==1
                perm(inds,:)=inds;
            else
                [~,indsReord]=sort(rand(nInds,Niter)); %This is a generalization of randperm. Shuffled orders.
                perm(inds,:)=inds(indsReord); %Shuffle the indices we found before
            end
        end
    end
    
    RRreduced=RRreduced(subsetiter,:);
    
    ssE_full_rand(:,:,j)=shuffleF_unpaired(Xfull(subsetiter,:),RRreduced,perm,leastnansind);
    ssE_reduced_rand(:,:,j)=shuffleF_unpaired(Xreduced(subsetiter,:),RRreduced,perm,leastnansind);
    
    p_full_rand(j)=nnz(XCols2Terms==(j+1));
    %p_reduced_rand=0; This is implied in the Frand equation below.
    
end

%The residuals under the reduced model only have the degrees of freedom
%from the levels of the factor that was not removed. They do not have the
%same degrees of freedom as the full model. The ssE_reduced for the reduced
%model and therefore the randomly shuffled data is 0.

Fstat=((ssE_reduced-ssE_full)./(p_full-p_reduced))./(ssE_full./(n-p_full));
Fstatrand=((ssE_reduced_rand-ssE_full_rand)./(p_full_rand))./(ssE_full./(n-p_full_rand));

Fstatrand=permute(Fstatrand,[3,2,1]);

%Find the appropriate percentile of the F statistics to use as a threshold.
%Use the F-statistics across time but separate for each term of the model.
Fstatrandsort=sort(reshape(Fstatrand,size(Fstatrand,1),[]),2,'ascend');
threshold=NaN(length(termstocalcF),1);
for j=1:length(termstocalcF)
threshold(j)=Fstatrandsort(j,round((1-p)*nnz(~isnan(Fstatrandsort(j,:)))));
end

%Threshold the actual and permuted data.
sig_ind=Fstat>threshold;
sig_ind_rand=Fstatrand>threshold;

%We then take the difference of the significance matrices across the time
%dimension. The result has a 1 at the start of each cluster and and a -1 at
%the end of each cluster. To prevent missing clusters that start or end at
%the end of the analyzed time, "add" a non-significant timepoint at the
%beginning and end of the data. This will be removed later.
sigind=cat(2,false(length(termstocalcF),1),sig_ind,false(length(termstocalcF),1)); 
sigdiff=diff(sigind,[],2); %Subtract over times. This removes the added timepoints.
Fclust=cell(1,length(termstocalcF));
clusts=cell(1,length(termstocalcF));
for j=1:length(termstocalcF)
    %Find start and end indices of each cluster
        cluststart=find(sigdiff(j,:,:)==1);
        clustend=find(sigdiff(j,:,:)==-1)-1;

        %Find each cluster statistic
        Fclust{j}=zeros(length(cluststart),1);
        for i=1:length(cluststart)
            Fclust{j}(i)=sum(Fstat(j,cluststart(i):clustend(i)));
        end
        clusts{j}=[cluststart',clustend']; %Save the start and endpoints for output

end

sigindrand=cat(2,false(length(termstocalcF),1,Niter),gather(sig_ind_rand),false(length(termstocalcF),1,Niter));
sigdiff=diff(sigindrand,[],2); %Subtract over times. This removes the added timepoints.

%Prellocate matrix of maximum cluster statistics for each permutation
Fclustrandmax=NaN*ones(length(termstocalcF),Niter);
for j=1:length(termstocalcF)

    if size(Fclust{j},1)>0
        %Find start and end indices of each cluster
        cluststart=find(sigdiff(j,:,:)==1);
        clustend=find(sigdiff(j,:,:)==-1)-1;

        %Convert to subscripts. The first subscript is the time index and
        %the second is the iteration.
        [cluststartx,cluststarty]=ind2sub([Ntimes+1,Niter],cluststart);
        [clustendx,~]=ind2sub([Ntimes+1,Niter],clustend);

        %Now we will use accumulation to calculate the cluster statistics. 
        %Generate a cluster index for each cluster and replicate it by the
        %length of the cluster.
        clustLength=clustendx-cluststartx+1;
        subs=repelem(1:length(cluststartx),clustLength);
        Fstatranditer=Fstatrand(j,:,:);
        clustsum=accumarray(subs',Fstatranditer(sig_ind_rand(j,:,:)),[],@sum);

        %Find the maximum cluster statistic for each iteration. Use the
        %iteration index from above.
        Fclustrandmax(j,:)=accumarray(cluststarty,clustsum,[Niter,1],@max,0);
    end

end

%Compare cluster statistics to the null distribution and calculate p-values

hmat=false(length(termstocalcF),Ntimes);
pout=NaN.*ones(length(termstocalcF),Ntimes);

for j=1:length(termstocalcF)
    if size(Fclust{j},1)>0
        pclusts=1-sum(bsxfun(@gt,Fclust{j},Fclustrandmax(j,:)),2)/Niter;
    else
        pclusts=[];
    end
    
    coords=[];
    for ii=1:length(pclusts)
        pout(j,clusts{j}(ii,1):clusts{j}(ii,2))=pclusts(ii);
        
        if pclusts(ii)<pclust
            coords=[coords;(clusts{j}(ii,1):clusts{j}(ii,2))'];
        end
    end
    
    if isempty(coords)
        h=false(1,Ntimes);
    else
        h=sparse(coords,1,1,Ntimes,1);
        
        h=logical(full(h));
    end
    hmat(j,:)=h;
end

