data=load('data_FLOOR1_BAFFLE_total_repair.mat');
cir=data.cir(:,1:50)+data.cir(:,51:100)*1j;

ANGLE=[];
pathIndex =1:50;
tic;
for Index=1:8:size(cir,1)
    [angle,Pmu] = MUSIC(cir(Index:Index+7,:),pathIndex);
    ANGLE=[ANGLE;angle];
end

writematrix(ANGLE,['data_wood_test_main_lobby1_anglMeas.txt'],'WriteMode','overwrite');
