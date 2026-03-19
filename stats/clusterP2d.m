function [h,pout,clusts,Fstat,threshold]=clusterP2d(Fstat,Fstatrand,p,pclust)

% This function performs the within-units cluster mass test to test whether
% multiple conditions (Ngroups) have distinct firing rates during adjacent
% points in time.
% 
% Inputs:
% 
% RR: Ntimes x Nunits x Ngroups x Nf array
%   Nunits can refer to neurons if all conditions are tested in each
%   neuron. In this case each Ntimes x 1 x Ngroups sub-matrix refers to the
%   PSTH of each neuron for each condition. Nunits can instead refer to
%   trials within one neuron if each condition is tested on each trial.
%   
%   This function is GPU-optimmized. To use GPU-optimization, RR should be
%   a gpuArray.
%
%   Data should be balanced though we do support missing timepoints, which
%   should be indicated with NaNs. This feature is experimental.
%
% p: scalar
%   p-value that defines the threshold to define clusters
%
% pclust: scalar
%   p-value that defines significance for each cluster
%
% Niter: scalar
%   Number of permutations
%
%
% Outputs:
% h: Ntimes x 1 logical vector
%   True for time points in significant clusters, false otherwise
%
% pout: Ntimes x 1 vector
%   p-value for each point in clusters that are tested. These are the
%   p-values of each cluster, not separate p-values for each time point.
%   Time points not in a cluster are set to NaN.
%
% clusts: Nclusts x 2 matrix
%   Each row contains the starting and ending indices for each cluster
%
% Fstat: Ntimes x 1 vector
%   F-statistics used to generate the clusters
%
% RRrand: Ntimes x Nunits x Ngroups x maxiter array
%   Permuted data for the last iteration of permutations (see code below).
%   To output all permutations set maxiter equal to Niter.
%
% Fclustrandmax: Niter x 1 vector
%   Null distribution of cluster statistics
% 

%Understand the data
dataDim=size(Fstat);
Niter=size(Fstatrand,3);

threshold=prctile(Fstatrand,(1-p)*100,'all');

sig_ind=Fstat>threshold; %points which define clusters

clusts=regionprops(sig_ind,'PixelIdxList','Area','PixelList');

clustid=repelem((1:length(clusts))',vertcat(clusts(:).Area));
sigids=vertcat(clusts(:).PixelIdxList);
Fclust=accumarray(clustid,Fstat(sigids),[],@sum);

sig_ind_rand=Fstatrand>threshold;

Fclustrandmax=zeros(Niter,1);
for i=1:Niter
    clusts_rand=regionprops(sig_ind_rand(:,:,i),'PixelIdxList','Area');
    if ~isempty(clusts_rand)
        clustidrand=repelem((1:length(clusts_rand))',vertcat(clusts_rand(:).Area),1);
        sigidsrand=vertcat(clusts_rand(:).PixelIdxList)+(i-1)*dataDim(1)*dataDim(2);
        Fclustrand=accumarray(clustidrand,Fstatrand(sigidsrand),[],@sum);
        Fclustrandmax(i)=max(Fclustrand);
        
    end
end

pclusts=1-sum(bsxfun(@gt,Fclust',Fclustrandmax))/Niter;
pout=NaN.*ones(dataDim(1),dataDim(2));
pout(sigids)=pclusts(clustid);

h=false(dataDim(1),dataDim(2));
h(vertcat(clusts(pclusts<pclust).PixelIdxList))=true;

for i=1:length(pclusts)
    clusts(i).p=pclusts(i);
end