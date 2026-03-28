clc;clear
ite=50;
increment=0.01;

probtype=1;
[truePF,n,lb,ub]=problem(probtype);
[PF,PFeco,fitness,fitnessr]=WMOSOS(probtype,increment,ite,lb,ub,n);

clf
hold on
plot(truePF(:,1),truePF(:,2))
scatter(PF(:,1),PF(:,2),'filled')
legend('True PF','WMOSOS Result')
grid on
hold off
xlabel('fobj1')
ylabel('fobj2')
pause(0.01)
