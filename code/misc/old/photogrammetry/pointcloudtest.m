data = importdata("data/Exp 114 result.txt");
pts = data(:,1:3);
colors = data(:,4:6);
normals = data(:,7:9);

ptCloud = pointCloud(pts,"Color",colors/255);


viewer = pcviewer(ptCloud);

pts_h = [pts, ones(size(pts,1),1)]; % homogeneous coordinates
pts_t_h = (A' * pts_h')';
pts_t = pts_t_h(:,1:3);

ptCloud_t = pointCloud(pts_t,"Color",colors/255);
viewer = pcviewer(ptCloud);