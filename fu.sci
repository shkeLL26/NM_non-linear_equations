//NONLINEAR EQUATIONS
clc;
clear;
eps = 0.000001;
x=0.1:0.1:10; 
function l=fu(x), 
  l=2 - 0.5*x^2 - 0.5*(x^(-1)).*sin(x) - x; 
endfunction;
y1=2 - 0.5*x^2 - x;
y2=0.5*(x^(-1)).*sin(x);
clf();
plot2d(x,y1,3,"065");
plot2d(x,y2,5,"065");
//we specify the region of one root x based on graphical information
x=0.5:0.1:1.5;

printf("\n\nSimple iterations method\n");
DD=diag(numdiff(fu,x))';
minDD=min(abs(DD));
maxDD=max(abs(DD));
tau=2/(maxDD+minDD);
function l=Fsim(x), l=x + tau*fu(x); endfunction;
Ds=diag(numdiff(Fsim,x))';
q=max(abs(Ds));
if(q<1)
	printf("Method can be used\n");
end
X=0.5;
eps1=eps*(1-q)/q;
Step=ceil(log(eps1*(1-q)/abs(fu(X)-X))/log(q))/2;
for i=1:Step
  XK=X;
  X=Fsim(X);
  printf("Step %d |x(%d)=%.8f | f(x)=%.8f | delta %.8f\n",i, i, XK,X,abs(X-XK));
end;

printf("\n\nNewton method\n");
function l=Fn(x)
  xVect = x;
  l=x - (fu(x)./diag(numdiff(fu,xVect))); 
endfunction;
Ds=diag(numdiff(Fn,x))';
q=max(abs(Ds));
if(q<1)
	printf("Method can be used\n");
end
X=0.5;
XK=X+10;
k=0;
while (abs(X-XK)>eps)
  XK=X;
  X=Fn(X);
  k=k+1;
  printf("Step %d |x(%d)=%.8f | f(x)=%.8f | delta %.8f\n",k, k, XK,X,abs(X-XK));
end;

printf("\n\nSecant method\n");
y = x;
function l=Fs(x, y)
  l=x - fu(x)*(x-y)/(fu(x)-fu(y)); 
endfunction;
for i = 1:length(x)
  for j = 1:length(y)
    Ds(i) = numdiff(Fs, x(i), x(j));
  end
end
q=max(abs(Ds));
if(q<1)
	printf("Method can be used\n");
end
XLast=0.5;
X=fu(XLast);
XK=X+10;
k=0;
while (abs(X-XK)>eps)
  XK=X;
  X=Fs(X, XLast);
  XLast = XK;
  k=k+1;
  printf("Step %d |x(%d)=%.8f | f(x)=%.8f | delta %.10f\n",k, k, XK,X,abs(X-XK));
end;

