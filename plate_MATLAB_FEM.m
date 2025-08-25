% =========================================================================
%      Automated MATLAB Code for Rectangular Plate Bending FEM
% =========================================================================
% Author: Ritu Raj IITK
%
%
% This includes an enhanced post-processing section that uses
% 2D interpolation to generate high-quality, smooth plots for deflection
% and stress, providing excellent visuals.
% =========================================================================

clear; clc; close all;

% --- Material and Geometric Properties ---
E = 200e9;              % Young's modulus (Pa)
nu = 0.3;               % Poisson's ratio
h = 0.004;              % Plate thickness (m)
a = 0.5;                % Plate length in x-direction (m)
b = 0.5;                % Plate length in y-direction (m)
q0 = 1000;              % Uniform load (N/m^2)
yield_stress = 450e6;   % Yield stress (Pa)
D = E * h^3 / (12 * (1 - nu^2)); % Flexural rigidity

% --- User Input for Mesh and Boundary Conditions ---
num_elements_total = input('Enter the total number of elements (must be a perfect square, e.g., 16, 64, 144): ');
sqrt_elements = sqrt(num_elements_total);
if mod(sqrt_elements, 1) ~= 0, error('Number of elements must be a perfect square.'); end
nx = sqrt_elements; ny = sqrt_elements;
fprintf('Using a %d x %d element mesh.\n', nx, ny);

bc_type = input('Enter the boundary condition (e.g., SSSS, CSFC, SCSC): ', 's');
bc_type = upper(bc_type);
if length(bc_type) ~= 4 || any(~ismember(bc_type, 'SCF')), error('Invalid boundary condition.'); end

% --- Dynamic Mesh Generation ---
num_nodes_x = nx + 1; num_nodes_y = ny + 1;
num_nodes = num_nodes_x * num_nodes_y;
coor = zeros(num_nodes, 2);
dx = a / nx; dy = b / ny;
node_counter = 1;
for j = 0:ny
    for i = 0:nx
        coor(node_counter, :) = [i * dx, j * dy];
        node_counter = node_counter + 1;
    end
end
elements = zeros(num_elements_total, 4);
elem_counter = 1;
for j = 0:(ny-1)
    for i = 0:(nx-1)
        n1 = (i + j * num_nodes_x) + 1;
        n2 = (i + 1 + j * num_nodes_x) + 1;
        n3 = (i + 1 + (j + 1) * num_nodes_x) + 1;
        n4 = (i + (j + 1) * num_nodes_x) + 1;
        elements(elem_counter, :) = [n1 n2 n3 n4];
        elem_counter = elem_counter + 1;
    end
end

% --- Boundary Condition Application ---
faces_nodes{1} = 1:num_nodes_x;
faces_nodes{2} = num_nodes_x:num_nodes_x:num_nodes;
faces_nodes{3} = (num_nodes_x * ny + 1) : num_nodes;
faces_nodes{4} = 1:num_nodes_x:(num_nodes_x * ny + 1);
fixed_dofs = [];
for face_idx = 1:4
    current_nodes = faces_nodes{face_idx};
    bc_char = bc_type(face_idx);
    for node_num = current_nodes
        dof_w = 4*(node_num-1)+1; dof_dwdx = 4*(node_num-1)+2; dof_dwdy = 4*(node_num-1)+3;
        if bc_char == 'S'
            fixed_dofs = [fixed_dofs, dof_w];
            if face_idx == 1 || face_idx == 3, fixed_dofs = [fixed_dofs, dof_dwdx]; end
            if face_idx == 2 || face_idx == 4, fixed_dofs = [fixed_dofs, dof_dwdy]; end
        elseif bc_char == 'C'
            fixed_dofs = [fixed_dofs, dof_w, dof_dwdx, dof_dwdy];
        end
    end
end
if ismember(bc_type(4),'SC') && ismember(bc_type(1),'SC'), fixed_dofs=[fixed_dofs, 4*(1-1)+4]; end
if ismember(bc_type(1),'SC') && ismember(bc_type(2),'SC'), fixed_dofs=[fixed_dofs, 4*(num_nodes_x-1)+4]; end
if ismember(bc_type(2),'SC') && ismember(bc_type(3),'SC'), fixed_dofs=[fixed_dofs, 4*(num_nodes-1)+4]; end
if ismember(bc_type(3),'SC') && ismember(bc_type(4),'SC'), fixed_dofs=[fixed_dofs, 4*((num_nodes_x*ny+1)-1)+4]; end
fixed_dofs = unique(fixed_dofs);
disp('Fixed Degrees of Freedom:'); disp(fixed_dofs');

% --- FEM Core: Assembly ---
ndof = num_nodes * 4;
K_global = zeros(ndof, ndof);
F_global = zeros(ndof, 1);
syms x y;
for ielem = 1:num_elements_total
    nodes = elements(ielem, :);
    na1 = coor(nodes(1), 1); na2 = coor(nodes(2), 1);
    nb1 = coor(nodes(1), 2); nb2 = coor(nodes(4), 2);
    nlex = na2 - na1; nley = nb2 - nb1;
    H_x1 = (1/nlex^2)*(x-na2)^2*(1+2*(x-na1)/nlex); H_x2 = (1/nlex^2)*((x-na1)*(x-na2)^2);
    H_x3 = (1/nlex^2)*(x-na1)^2*(1-2*(x-na2)/nlex); H_x4 = (1/nlex^2)*((x-na1)^2*(x-na2));
    H_y1 = (1/nley^2)*(y-nb2)^2*(1+2*(y-nb1)/nley); H_y2 = (1/nley^2)*((y-nb1)*(y-nb2)^2);
    H_y3 = (1/nley^2)*(y-nb1)^2*(1-2*(y-nb2)/nley); H_y4 = (1/nley^2)*((y-nb1)^2*(y-nb2));
    m=4; NN = sym(zeros(m^2,1));
    NN(1:4)=[H_x1*H_y1; H_x2*H_y1; H_x1*H_y2; H_x2*H_y2]; NN(5:8)=[H_x3*H_y1; H_x4*H_y1; H_x3*H_y2; H_x4*H_y2];
    NN(9:12)=[H_x3*H_y3; H_x4*H_y3; H_x3*H_y4; H_x4*H_y4]; NN(13:16)=[H_x1*H_y3; H_x2*H_y3; H_x1*H_y4; H_x2*H_y4];
    NN_xx = diff(NN,x,2); NN_yy = diff(NN,y,2); NN_xy = diff(diff(NN,x),y);
    fprintf('Computing stiffness matrix for element %d/%d...\n', ielem, num_elements_total);
    K_elem = zeros(m^2, m^2);
    for i = 1:m^2
        for j = 1:m^2
            K_elem(i,j) = double(int(int(D * (NN_xx(j)*NN_xx(i) + NN_yy(j)*NN_yy(i) + nu*(NN_xx(j)*NN_yy(i) + NN_yy(j)*NN_xx(i)) + 2*(1-nu)*NN_xy(j)*NN_xy(i)), x, na1, na2), y, nb1, nb2));
        end
    end
    F_elem = double(int(int(q0*NN,x,na1,na2),y,nb1,nb2));
    destm = zeros(1,m^2);
    for node_idx=1:4
        global_node=nodes(node_idx); start_idx=4*(node_idx-1)+1; destm(start_idx:start_idx+3)=4*(global_node-1)+(1:4); 
    end
    K_global(destm, destm) = K_global(destm, destm) + K_elem;
    F_global(destm) = F_global(destm) + F_elem;
end

% --- System Solution ---
K_mod = K_global; F_mod = F_global;
for i = 1:length(fixed_dofs)
    dof = fixed_dofs(i); 
    K_mod(dof,:)=0;
    K_mod(:,dof)=0; 
    K_mod(dof,dof)=1; 
    F_mod(dof)=0; 
end
fprintf('Solving the global system...\n');
alpha = K_mod \ F_mod;

% =========================================================================
% --- ENHANCED Post-Processing with Interpolation for Smooth Plots ---
% =========================================================================

% --- 1. Get Solution on the Coarse FEM Nodal Grid ---
w_nodal = alpha(1:4:end);
w_grid = reshape(w_nodal, num_nodes_x, num_nodes_y)';
x_node_coords = reshape(coor(:,1), num_nodes_x, num_nodes_y)';
y_node_coords = reshape(coor(:,2), num_nodes_x, num_nodes_y)';
fprintf('--- Post-Processing Results ---\n');
% Display the result in meters in the command window for consistency
fprintf('Maximum deflection (at nodes): %.5e m\n', max(w_grid(:)));

% --- 2. Create a Fine Grid for Smooth Plotting ---
plot_points = 100; % Increase for even smoother plots
x_fine = linspace(0, a, plot_points);
y_fine = linspace(0, b, plot_points);
[X_fine, Y_fine] = meshgrid(x_fine, y_fine);

% --- 3. Interpolate Deflection onto the Fine Grid ---
% Use 'spline' for a very smooth C2 continuous surface
W_fine_interp = interp2(x_node_coords, y_node_coords, w_grid, X_fine, Y_fine, 'spline');

% --- 4. Plot the Smooth Deflection Surface in Millimeters ---
figure('Name', 'Plate Deflection (High Quality)');
% MODIFICATION: Multiply by 1000 to convert deflection from m to mm
surf(X_fine, Y_fine, W_fine_interp * 1000, 'EdgeColor', 'none', 'FaceAlpha', 0.9);
title(['Plate Deflection - BC: ' bc_type], 'FontSize', 14);
xlabel('x (m)');
ylabel('y (m)');
% MODIFICATION: Update the z-axis label to 'mm'
zlabel('Deflection w (mm)');
hcb = colorbar;
title(hcb, '(mm)'); % Add units to the colorbar title
light; lighting phong; % Add lighting for better 3D effect
axis equal; view(3);
colormap jet;


% --- 5. Stress Calculation and Smooth Plotting ---
[dwdx, dwdy] = gradient(w_grid, dx, dy);
[d2wdx2, d2wdxdy] = gradient(dwdx, dx, dy);
[~, d2wdy2] = gradient(dwdy, dx, dy);

z_top = h/2;
sigma_xx = -z_top * E/(1-nu^2) * (d2wdx2 + nu*d2wdy2);
sigma_yy = -z_top * E/(1-nu^2) * (d2wdy2 + nu*d2wdx2);
sigma_xy = -z_top * E/(1+nu) * d2wdxdy;
sigma_vm_grid = sqrt(sigma_xx.^2 + sigma_yy.^2 - sigma_xx.*sigma_yy + 3*sigma_xy.^2);

% Interpolate Von Mises stress onto the fine grid
sigma_vm_fine_interp = interp2(x_node_coords, y_node_coords, sigma_vm_grid, X_fine, Y_fine, 'spline');

figure('Name', 'Von Mises Stress (High Quality)');
contourf(X_fine, Y_fine, sigma_vm_fine_interp, 40, 'LineStyle', 'none');
title(['Von Mises Stress (Top Surface) - BC: ' bc_type], 'FontSize', 14);
xlabel('x (m)'); ylabel('y (m)');
hcb = colorbar; title(hcb, 'Stress (Pa)');
colormap jet; axis equal;

fprintf('Maximum Von Mises stress (at nodes): %.5e Pa\n', max(sigma_vm_grid(:)));
if max(sigma_vm_grid(:)) >= yield_stress
    disp('*** WARNING: Maximum stress exceeds yield stress. ***');
else
    disp('Maximum stress is within the yield limit.');
end