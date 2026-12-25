function R = eul2rotm (e)
% Replication shim (not by the authors): Robotics System Toolbox eul2rotm,
% default 'ZYX' order, one row vector [z y x] in radians.
c = cos (e);  s = sin (e);
Rz = [c(1), -s(1), 0; s(1), c(1), 0; 0, 0, 1];
Ry = [c(2), 0, s(2); 0, 1, 0; -s(2), 0, c(2)];
Rx = [1, 0, 0; 0, c(3), -s(3); 0, s(3), c(3)];
R = Rz*Ry*Rx;
end
