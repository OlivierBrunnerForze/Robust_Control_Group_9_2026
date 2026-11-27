
%% Fixed Structure MIMO Controller

s = tf('s');

%% 1. Define tunable controller parameters

Kp1 = realp('Kp1', 1);
Ki1 = realp('Ki1', 1);
Kd1 = realp('Kd1', 1);
Tf1 = realp('Tf1', 1);      %time constant of derivative filter

Kp2 = realp('Kp2', 1);
Kp3 = realp('Kp3', 1);

Kp4 = realp('Kp4', 1);
Ki4 = realp('Ki4', 1);


%% 2. Define controller structure

C_struct1 = Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1);
C_struct2 = Kp2;
C_struct3 = Kp3;
C_struct4 = Kp4 + Ki4/s;

K_struct = [C_struct1, C_struct2;
    C_struct3, C_struct4];


%% 3. Create generalized plant

% Performance weight Wp
Wp_con = Wp;
Wp_con.u = 'v';
Wp_con.y = 'z1';

% Control weight Wu
Wu_con = Wu;
Wu_con.u = 'u';
Wu_con.y = 'z2';

% Floating Wind Turbine model
G_con = FWT(:,1:2);
G_con.u = 'u';
G_con.y = 'y_nom';

% Structured controller
K_con = K_struct;
K_con.u = 'v';
K_con.y = 'u';

% Summing junction
Sum_con = sumblk('v = y_nom + w', 2);

% Generalized plant
P_con_hinf = connect(G_con, Wp_con, Wu_con, ...
    K_con, Sum_con, ...
    {'w'}, {'z1','z2'});


%% 4. Structured controller synthesis

opt = hinfstructOptions('Display', 'final', ...
    'RandomStart', 20);

N_mimo_struct = hinfstruct(P_con_hinf, opt);


%% 5. Extract optimized controller gains

Kp1 = N_mimo_struct.Blocks.Kp1.Value;
Ki1 = N_mimo_struct.Blocks.Ki1.Value;
Kd1 = N_mimo_struct.Blocks.Kd1.Value;
Tf1 = N_mimo_struct.Blocks.Tf1.Value;

Kp2 = N_mimo_struct.Blocks.Kp2.Value;
Kp3 = N_mimo_struct.Blocks.Kp3.Value;

Kp4 = N_mimo_struct.Blocks.Kp4.Value;
Ki4 = N_mimo_struct.Blocks.Ki4.Value;


%% 6. Reconstruct optimized MIMO controller

K_mimo_struct = [Kp1 + Ki1/s + (Kd1*s)/(Tf1*s + 1), Kp2;
    Kp3, Kp4 + Ki4/s];
