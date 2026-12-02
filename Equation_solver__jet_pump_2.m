P_1 = 13.4359;                   % bar
T_1 = 348.593;                  % K
R_univ = 8.31434e3;         % J/kmolK
MW_nh3 = 17;                 % kg/kmol
MW_flue = 29;               % kg/kmol
mu_nh3 = 12e-6;             % Pa-s
mu_flue = 1e-5;             % Pa-s
gamma_nh3 = 1.33;
gamma_flue = 1.4;
D_1 = 4*0.0254;             % m
D_3 = 1.5*0.0254;             % m
m_1 = 4.75763984858;                    % kg/s
P_3 = 13.163;                   % bar
T_3 = 2751.98;                  % K
f = 1*0.015;                  % Friction factor

% Converging Nozzle %
fprintf('D_1 = %f m\n',D_1);
disp('Diffuser inlet diameter must be less than D_1')
prompt = "Diffuser inlet Diameter (D_2) = ";
D_2 = input(prompt);
prompt = "Tappering Angle (in degrees) = ";
alpha = input(prompt);
angle_conv = alpha*pi/180;
rho_1 = (P_1*10^5*MW_nh3)/(R_univ*T_1);
A_1 = (pi*(D_1)^2)/4;
V_1 = m_1/(rho_1*A_1);
fprintf('Velocity at Point 1 = %f m/s\n',V_1);

    % Speed of Sound %
    a_1 = ((gamma_nh3*R_univ*T_1)/(MW_nh3))^(1/2); 
    % Mach Number %
    M_1 = V_1/a_1;
    fprintf('Mach Number at Point 1 = %f\n',M_1);
    % Condition for choking at diffuser inlet %
    P_2_Choke = P_1*((D_1/D_2)^2)*(M_1)*((2+(gamma_nh3-1)*(M_1)^2)/(2+(gamma_nh3-1)))^(1/2);
    fprintf('the choking pressure at point 2 is = %f\n',P_2_Choke);
    L_nh3 = (D_1 - D_2)/(2*tan(0.5*angle_conv));
    fprintf('Length of converging nozzle = %f m\n',L_nh3);
    odefunc = @ (t,y) (((1/4*gamma_nh3*y^2*f)+(2*tan(0.5*angle_conv))/(D_1-2*tan(0.5*angle_conv)*t))*(y*(2+(gamma_nh3-1)*y^2)/(1-y^2)));
    % the above ODE is derived out of the equation given in the pdf for
    % friction with area change. 
    tspan = [0 L_nh3];
    y0 = M_1;
    [t,y] = ode45(odefunc,tspan,y0);
    fprintf('Mach Number at point 2 = %f\n',y(end));
    P_2 = P_1*((D_1/D_2)^2)*(M_1/y(end))*((2+(gamma_nh3-1)*(M_1)^2)/(2+(gamma_nh3-1)*(y(end))^2))^(1/2);
    if y(end) < 0
        disp('Negative Mach Number Reported at point 2')
    end 
    if P_2<=P_2_Choke && P_2>P_1
        disp('Pressure Limit exceeded (Max Pr = P_1)')
    end
    if P_2<=P_2_Choke && P_2<P_1 || y(end) > 1
        disp('Flow in supersonic regime at point 2')
    end
    if P_2>P_2_Choke && P_2<P_3
        disp('Below are the properties at point 2')
        fprintf('Pressure = %f bar\n',P_2);
        T_2 = T_1*((2+(gamma_nh3-1)*(M_1)^2)/(2+(gamma_nh3-1)*(y(end))^2));
        fprintf('Temperature = %f K\n',T_2);
        rho_2 = (P_2*MW_nh3*10^5)/(R_univ*T_2);
        fprintf('Density = %f kg/m^3\n',rho_2);
        a_2 = (gamma_nh3*R_univ*T_2/MW_nh3)^(0.5);
        V_2 = y(end)*a_2;
        fprintf('Velocity = %f m/s\n',V_2);
        A_2 = pi*((D_2)^2)/4;
        fprintf('Below are the properties at point 3\n');
        fprintf('Pressure = %f bar\n',P_3);
        fprintf('Temperature = %f K\n',T_3);
        rho_3 = (P_3*10^5*MW_flue)/(R_univ*T_3);
        fprintf('Density = %f kg/m^3\n',rho_3);
        Cp_flue = gamma_flue*R_univ/((gamma_flue-1)*(MW_flue));
        Cp_nh3 = gamma_nh3*R_univ/((gamma_nh3-1)*(MW_nh3));
        prompt = 'Enter the length of flue gas (in m) = ';
        L_fluegas = input(prompt);
        P_2_new = 12.8999;
        syms M_3 M_4
        eq1 = (P_2_new/P_3) - (M_3/M_4)*((2+(gamma_flue-1)*M_3^2)/(2+(gamma_flue-1)*M_4^2))^0.5 == 0;
        eq2 = L_fluegas - (D_3/f)*((1/gamma_flue)*(((1/M_3)^2)-((1/M_4)^2)) + ((gamma_flue+1)/(2*gamma_flue))*log(((M_3/M_4)^2)*(2+(gamma_flue-1)*M_4^2)/(2+(gamma_flue-1)*M_3^2))) == 0;
        equations = [eq1,eq2];
        Variables = [M_3,M_4];
        [M_p3,M_p4] = vpasolve(equations,Variables);
        if M_p3 < 0 && M_p4 < 0
            M_p3_final = -M_p3;
            M_p4_final = -M_p4;
        end
        if M_p3 >= 0 && M_p4 >= 0
            M_p3_final = M_p3;
            M_p4_final = M_p4;
        end
        if M_p3_final >= 1 || M_p4_final >= 1
            disp('Supersoinc condition reported in the flue gas line')
        end
        if M_p3_final < 1 && M_p4_final < 1
            fprintf('Mach Number = %f\n',M_p3_final);
            V_3 = M_p3_final*sqrt(gamma_flue*R_univ*T_3/MW_flue);
            fprintf('Velocity = %f m/s\n',V_3);
            disp('below are the properties at point 4')
            fprintf('Pressure = %f bar\n',P_2);
            T_4 = T_3*((2+(gamma_flue-1)*M_p3_final^2)/(2+(gamma_flue-1)*M_p4_final^2));
            fprintf('Temperature = %f K\n',T_4);
            V_4 = M_p4_final*sqrt(gamma_flue*R_univ*T_4/MW_flue);
            rho_4 = (P_2*10^5*MW_flue)/(R_univ*T_4);
            fprintf('Density = %f kg/m^3\n',rho_4);
            fprintf('Mach Number = %f\n',M_p4_final);
            fprintf('Velocity = %f m/s\n',V_4);
            m_4_out = rho_4*(22/7)*(D_3)^2*V_4/4;
            fprintf('mass flow rate in flue gas line = %f kg/s\n',m_4_out);
            disp('below are the properties at point 5 (mixing zone)')
            gamma_mix = (m_1*gamma_nh3 + m_4_out*gamma_flue)/(m_1 + m_4_out);
            X_nh3 = (m_1/MW_nh3)/((m_1/MW_nh3)+(m_4_out/MW_flue));
            X_flue = 1 - X_nh3;
            MW_mix = X_nh3*MW_nh3 + X_flue*MW_flue;
            Cp_mix = gamma_mix*R_univ/((gamma_mix-1)*MW_mix);
            Cp_1 = gamma_nh3*R_univ/((gamma_nh3-1)*MW_nh3);
            Cp_2 = gamma_flue*R_univ/((gamma_flue-1)*MW_flue);
            Cv_1 = Cp_1/gamma_nh3;
            Cv_2 = Cp_2/gamma_flue;
            Cv_mix = Cp_mix/gamma_mix;

            m_mix = m_1 + m_4_out;
            P_mix = 12.16;
            V_mix = (m_1*V_2 + m_4_out*V_4)/m_mix;
            T_mix = ((m_1*T_1 + m_4_out*T_3)/m_mix) + ((MW_mix*(gamma_mix-1))*((m_1*(V_1^2)/2) + (m_4_out*(V_3^2)/2))/(m_mix*gamma_mix*R_univ)) - ((V_mix^2)*MW_mix*(gamma_mix-1))/(gamma_mix*R_univ*2);
            %T_mix = (((m_1*Cv_1*T_2)+(m_4_out*Cv_2*T_4))/((m_1 + m_4_out)*Cv_mix));
            rho_mix = (P_mix*10^5*MW_mix)/(R_univ*T_mix);
            M_mix = V_mix/sqrt(gamma_mix*R_univ*T_mix/MW_mix);
            fprintf('Pressure = %f bar\n',P_mix);
            fprintf('MW_mix = %f bar\n',MW_mix);
            fprintf('Temperature = %f K\n',T_mix);
            fprintf('Density = %f kg/m^3\n',rho_mix);
            fprintf('Mach Number = %f\n',M_mix);
            fprintf('Velocity = %f m/s\n',V_mix);
            fprintf('mass flow rate of mixture = %f kg/s\n',m_mix);
            fprintf('mole fraction of NH3 = %f\n',X_nh3);
            fprintf('mole fraction of flue gas = %f\n',X_flue);
            if M_mix >= 1
                disp('Supersonic Condition Reached')
            end
            if M_mix < 1
               fprintf('Outlet Diameter Should be greater than mixture Inlet Diameter %f\n',D_2);
                    prompt = 'Diverging Nozzle Outlet Diameter = ';
                    D_6 = input(prompt);
                    L_mixture = (D_6 - D_2)/(2*tan(0.5*angle_conv));
                    fprintf('Length of Diverging Nozzle = %f m\n',L_mixture);
                    odefunc1 = @ (x,M) (((1/4*gamma_nh3*M^2*f)-(2*tan(0.5*angle_conv))/(D_2+2*tan(0.5*angle_conv)*x))*(M*(2+(gamma_nh3-1)*M^2)/(1-M^2)));
                    xspan = [0 L_mixture];
                    M0 = M_mix;
                    [x,M] = ode45(odefunc1,xspan,double(M0));
                    fprintf('Below are the properties at point 6\n');
                    P_6 = P_mix*((D_2/D_6)^2)*(M_mix/M(end))*((2+(gamma_mix-1)*(M_mix)^2)/(2+(gamma_mix-1)*(M(end))^2))^(1/2);
                    fprintf('Pressure = %f bar\n',P_6);
                    T_6 = T_mix*((2+(gamma_mix-1)*(M_mix)^2)/(2+(gamma_mix-1)*(M(end))^2));
                    fprintf('Temperature = %f K\n',T_6);
                    rho_6 = (P_6*10^5*MW_mix)/(R_univ*T_6);
                    fprintf('Density = %f kg/m^3\n',rho_6);
                    V_6 = M(end)*sqrt(gamma_mix*R_univ*T_6/MW_mix);
                    fprintf('Velocity = %f m/s\n',V_6);
                    fprintf('Mach Number = %f\n',M(end));
                    fprintf('ALL DIMENSIONAL PARAMETERS ARE AS FOLLOWS:\n');
                    fprintf('Inlet Diameter of Converging Nozzle = %f m\n',D_1);
                    fprintf('Tappering angle of Converging Nozzle = %f degrees\n',alpha);
                    fprintf('Length of Converging Nozzle = %f m\n',L_nh3);
                    fprintf('Outlet Diameter of Converging Nozzle = %f m\n',D_2);
                    fprintf('Constant Diameter of flue gas line = %f m\n',D_3);
                    fprintf('Length of flue gas line = %f m\n',L_fluegas);
                    fprintf('Inlet Diameter of Diverging Nozzle = %f m\n',D_2);
                    fprintf('Tappering angle of Diverging Nozzle = %f degrees\n',alpha);
                    fprintf('Length of Diverging Nozzle = %f m\n',L_mixture);
                    fprintf('Outlet Diameter of Diverging Nozzle = %f m\n',D_6); 
            end
        end
    end  
