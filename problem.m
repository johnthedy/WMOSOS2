function [truePF,n,lb,ub]=problem(probtype)

f1=0:0.01:1;
f1=f1';
if probtype==1
    n=30;
    g=1;
    h=1-sqrt(f1./g);
    f2=g.*h;
    lb=zeros(1,n);
    ub=ones(1,n);
elseif probtype==2
    n=30;
    g=1;
    h=1-(f1./g).^2;
    f2=g.*h;
    lb=zeros(1,n);
    ub=ones(1,n);
elseif probtype==3
    n=30;
    g=1;
    h=1-sqrt(f1./g)-(f1./g).*sin(10.*pi().*f1);
    f2=g.*h;
    lb=zeros(1,n);
    ub=ones(1,n);
elseif probtype==4
    n=10;
    g=1;
    h=1-sqrt(f1/g);
    f2=g*h;
    lb=zeros(1,n);lb(2:end)=-5;
    ub=ones(1,n);ub(2:end)=5;
elseif probtype==5
    f1=0.2807:0.01:1;
    f1=f1';
    n=10;
    g=1;
    h=1-(f1./g).^2;
    f2=g.*h;
    lb=zeros(1,n);
    ub=ones(1,n);
elseif probtype==6
    n=25;
    lb=ones(1,n).*0.01;
    ub=ones(1,n).*5;
    f1=0;f2=0;
end
truePF=[f1 f2];