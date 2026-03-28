function y=fobj(x,probtype)
[popsize,m]=size(x);

if probtype==1
    f1=x(:,1);
    d=zeros(popsize,1);
    for i=2:m
        d=d+x(:,i)./(m-1);
    end
    g=1+9.*d;
    h=1-sqrt(f1./g);
    f2=g.*h;
elseif probtype==2
    f1=x(:,1);
    d=zeros(popsize,1);
    for i=2:m
        d=d+x(:,i)./(m-1);
    end
    g=1+9.*d;
    h=1-(f1./g).^2;
    f2=g.*h;
elseif probtype==3
    f1=x(:,1);
    d=zeros(popsize,1);
    for i=2:m
        d=d+x(:,i)./(m-1);
    end
    g=1+9.*d;
    h=1-sqrt(f1./g)-(f1./g).*sin(10.*pi().*f1);
    f2=g.*h;
elseif probtype==4
    f1=x(:,1);
    d=zeros(popsize,1);
    for i=2:m
        d=d+(x(:,i).^2-10.*cos(4.*pi().*x(:,i)));
    end
    g=1+10.*(m-1)+d;
    h=1-sqrt(f1./g);
    f2=g.*h;
elseif probtype==5
    f1=1-exp(-4.*x(:,1)).*(sin(6.*pi().*x(:,1))).^6;
    d=zeros(popsize,1);
    for i=2:m
        d=d+x(:,i)./(m-1);
    end
    g=1+9.*d;
    h=1-(f1./g).^2;
    f2=g.*h;
end

y=[f1 f2];
end

