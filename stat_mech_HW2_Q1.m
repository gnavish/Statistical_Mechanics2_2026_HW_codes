%The external parameters in the simulation are the lattice type, lattice
%size, and tempewrature. The lattice is given to be a square lattice. The
%spin configuration will be stored in a square matrix of length L. We will
%calculate the energy of the spin configuration by iterating over the
%matrix and magnetization will be simply given by summing the entries of
%the matrix. We will be using the metroplois choice for reaching the
%equilibrium configuratrion and we will start with a random spin
%configuration.

%---------------------------------------------------------------------------
%Pexp()arameters
L=2;                                            %Length of lattice
T_max=5;
T_min=0.5;%Temperature
T_num=40;
J=1;
N_eq=10^(4);
N_MCS=10^(5);                                   %No of Monte carlo steps

Eavg_T=zeros(T_num,1);
Cavg_T=zeros(T_num,1);
Eavg_T_anal=zeros(T_num,1);
Cavg_T_anal=zeros(T_num,1);

for u=1:T_num
T=T_min+((T_max-T_min)/T_num)*(u-1);
%---------------------------------------------------------------------------
%Data structures
config_init=ones(L,L); 
config_before_MCstep=zeros(L,L);
config_after_MC_step=zeros(L,L);%spin config
E_MCS=zeros(N_MCS,1);                           %energy as a function of MC steps
E2_MCS=zeros(N_MCS,1);                          %E^2
M_MCS=zeros(N_MCS,1);                           %magnetizatrion

%---------------------------------------------------------------------------
%Initialization
%starting from a random configuration
for n=1:L
    for m=1:L

        r=rand(1,1);
        if(r<0.5)

            config_init(n,m)=-1;

        end


    end
end

config_before_MCstep=config_init;
config_after_MCstep=config_init;
%Monte carlo steps

%find energy of the configuration
for t=1:N_eq

    for attempt=1:(L^(2))

        config_before_MCstep=config_after_MCstep;
        E_before_MCstep=0;
        E_after_MCstep=0;
        delta_E=0;
    
        %Energy of configuration before the MC moe
        for n=1:L
            for m=1:L
    
                 E_before_MCstep=E_before_MCstep-J*config_before_MCstep(n,m)*config_before_MCstep(1+mod((n)-1,L),1+mod((m+1)-1,L));
                E_before_MCstep=E_before_MCstep-J*config_before_MCstep(n,m)*config_before_MCstep(1+mod((n+1)-1,L),1+mod((m)-1,L));
    
            end
        end

   

        %random MC move
    
        x_rand=randi([1,L],1,1);
        y_rand=randi([1,L],1,1);
        config_after_MCstep=config_before_MCstep;
        config_after_MCstep(x_rand,y_rand)=(-1)*config_after_MCstep(x_rand,y_rand);
    
    
        %Energy after MC move
        for n=1:L
            for m=1:L
    
                E_after_MCstep=E_after_MCstep-J*config_after_MCstep(n,m)*config_after_MCstep(1+mod((n)-1,L),1+mod((m+1)-1,L));
                E_after_MCstep=E_after_MCstep-J*config_after_MCstep(n,m)*config_after_MCstep(1+mod((n+1)-1,L),1+mod((m)-1,L));
    
            end
        end
    
    
        %Accept or reject?(Metropolis choice)
        delta_E=E_after_MCstep-E_before_MCstep;
        rand_metropolis=rand(1,1);
       
    
        if(delta_E>0)
    
            if(rand_metropolis>exp(-delta_E/T))
    
                config_after_MCstep=config_before_MCstep;
                E_after_MCstep=E_before_MCstep;
    
            end
    
        end

   end

end


%Assuming equillibriation, we will now record the equilibrium properties
%find energy of the configuration
for t=1:N_MCS

    for attept=1:(L^(2))

        config_before_MCstep=config_after_MCstep;
        E_before_MCstep=0;
        E_after_MCstep=0;
        delta_E=0;
    
        %Energy of configuration before the MC moe
        for n=1:L
            for m=1:L
    
                E_before_MCstep=E_before_MCstep-J*config_before_MCstep(n,m)*config_before_MCstep(1+mod((n)-1,L),1+mod((m+1)-1,L));
                E_before_MCstep=E_before_MCstep-J*config_before_MCstep(n,m)*config_before_MCstep(1+mod((n+1)-1,L),1+mod((m)-1,L));
    
            end
        end
    
    
        %random MC move
    
        x_rand=randi([1,L],1,1);
        y_rand=randi([1,L],1,1);
        config_after_MCstep=config_before_MCstep;
        config_after_MCstep(x_rand,y_rand)=(-1)*config_after_MCstep(x_rand,y_rand);
    
    
        %Energy after MC move
        for n=1:L
            for m=1:L
    
                E_after_MCstep=E_after_MCstep-J*config_after_MCstep(n,m)*config_after_MCstep(1+mod((n)-1,L),1+mod((m+1)-1,L));
                E_after_MCstep=E_after_MCstep-J*config_after_MCstep(n,m)*config_after_MCstep(1+mod((n+1)-1,L),1+mod((m)-1,L));
    
            end
        end
    
    
        %Accept or reject?(Metropolis choice)
        delta_E=E_after_MCstep-E_before_MCstep;
        rand_metropolis=rand(1,1);
       
    
        if(delta_E>0)
    
            if(rand_metropolis>exp(-delta_E/T))
    
                config_after_MCstep=config_before_MCstep;
                E_after_MCstep=E_before_MCstep;
    
            end
    
        end

    end

E_MCS(t)=E_after_MCstep;
E2_MCS(t)=(E_after_MCstep)^2;
M_MCS(t)=(1/(L^2))*sum(sum(config_after_MCstep,1),2);

end

Eavg_T(u)=(sum(E_MCS)/N_MCS)*(1/(L^2));
Cavg_T(u)=((sum(E2_MCS)*(1/N_MCS)-(1/(N_MCS^2))*((sum(E_MCS))^2))*(1/(T^2)))*(1/(L^2));

Eavg_T_anal(u)=(-2*J)*( (exp(8*J*(1/T))-exp(-8*J*(1/T))) / ((6+exp(8*J*(1/T))+exp(-8*J*(1/T)))) );
Cavg_T_anal(u)=16*(J^2)*(1/(T^2))*( (4+6*(( (exp(8*J*(1/T))-exp(-8*J*(1/T)))))) / ( ((6+ (exp(8*J*(1/T))-exp(-8*J*(1/T))))^2 ) ) );


end

temp=T_min:(T_max-T_min)/T_num:T_max-((T_max-T_min)/T_num);
figure
plot(temp,Cavg_T_anal,'--');
xlabel('T');
ylabel('C/N');
hold on
scatter(temp,Cavg_T);
legend('analytical result','MC result')

figure
plot(temp,Eavg_T_anal,'--');
xlabel('T');
ylabel('E/N');
hold on
scatter(temp,Eavg_T);
legend('analytical result','MC result')


