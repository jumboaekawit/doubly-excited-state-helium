A=csvread('eigenvalues.csv');
nrow=size(A,2);
hold on
xmin=0; xmax=20
axis([xmin,xmax,-10,0])
for col=2:size(A,2)
    plot(A(:,1),A(:,col))
end
Z=2;
for n=1:10
    plot([xmin,xmax],[-Z*Z/(n*n),-Z*Z/(n*n)],'k')
end
hold off