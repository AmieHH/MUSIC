


data=loadjson('E:\博士后工作目录\数据集\UWB定点数据集（华为项目组）\校准的json\data_10_206\dataset_human\dataset\dataset6.json');
ant_dist=[0;0.06;0.105;0.135;0.15;-0.135;-0.105;-0.06];

phase_d=reshape(cell2mat(struct2cell(data{1,2}.meaResult.respMeaResults(1).singleMeaResults)),[5,8]);
phase_d=phase_d(2,:)';
angl=acos((phase_d.*0.067)./(2*pi*ant_dist));

angle=rad2deg(angl);