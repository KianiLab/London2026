function y = piecewiseExp(params,x,pulse)
    
%     params(1:5)=abs(params(1:5));
%     params(1)=max(min(params(1),max(x)),0);
%     params(2)=min(max(params(2),params(1)),length(x));
%     params(7)=min(max(params(7),params(2)),length(x));
%     
%     y=-params(5)*exp(-params(3)*min(max(x-params(1),0),params(2)-params(1)))+params(5)*exp(-params(4)*min(max(x-params(2),0),params(7)-params(2)))+params(6);
    
%     params(3)=min(params(3),1);
%     params(4)=min(params(4),0.5);
if nargin<3
%     y=-params(3)*exp(-params(2)*max(x-params(1),0))+params(4);
    y=params(3)*(1-exp(-params(2)*max(x-params(1),0)))+0.5;
elseif pulse
    y=params(3)*sech(-params(2)*(x-params(1)))+params(4);
end
    
end