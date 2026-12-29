+++
title = 'Small-Signal Stability Analysis of Systems with Discrete Secondary Control'
date = 2026-12-29
draft = false
+++

## Introduction

This article demonstrates an approach to small-signal stability analysis of a system containing both continuous and discrete control. The standard continuous-time approach, based on linearizing state derivatives at an operating point, does not directly capture the complete sampled closed-loop dynamics when one controller updates at a fixed interval (hereafter, the sampling time $T_s$). The approach will be demonstrated on a simplified system described in the next section.

## Dynamic system under test

The system under test is a simplified model of a synchronous generator connected to an active load. It includes:
 - A governor controlling mechanical power $P_{mech}$. This is the primary control. 
 - A one-mass inertia model representing the generator mechanical system, namely its speed $\omega$. 
 - A secondary discrete control to adjust generator speed. 

The first two are continuous dynamic systems. The electrical system is omitted and represented by the active power load $P$. The block diagram of the system is shown in the figure below. 

![block diagram](/images/eigenvalues-discrete-control/bd.png)  
*Figure 1: Block diagram of the test system.*

1. The governor performs droop control according to the following expression:

    $$
    D=\frac{\omega-1}{P_{ref}-P_{mech}}
    $$ 

    where 1 pu is the nominal generator speed, $D$ is the droop, and $P_{ref}$ is the governor active power reference. Its control system consists of:
    - a PI controller with proportional and integral gains $K_p$ and $K_i$.
    - A first-order filter (with time constant $T$) for the output mechanical power.

2. The one-mass inertia model uses the swing equation to determine actual generator speed according to the following equation:

    $$
    \frac{d\omega}{dt}=\frac{P_{mech}-P}{2\omega H}
    $$

    where $H$ is the inertia constant of the rotating mass (in seconds).

3. The discrete secondary control uses a PI controller to restore generator speed to the reference $\omega_{ref}$ by adjusting $P_{ref}$.

**Note:** In this article, all quantities are specified in per units or pu.

## Continuous dynamic system model

The continuous generator system is represented using a state-space model with the following three states: 
 - $x_1=\omega$ for the generator speed,
 - $x_2$ for the PI-controller integrator,
 - and $x_3=P_{mech}$ for the  output filter. 

Thus, the model is described by the following system of equations:  

$$
\begin{aligned}
\frac{dx_1}{dt} &= \frac{x_3-P}{2x_1 H} \\\\[5pt]
\frac{dx_2}{dt} &= K_i e \\\\[5pt]
\frac{dx_3}{dt} &= \frac{y-x_3}{T} \\\\
e &= 1-x_1+D(P_{ref}-x_3) \\\\
y &= x_2 + K_p e
\end{aligned}
$$

The time response of the system is determined using the forward Euler method for simplicity:

$$
x[t+dT]=x[t]+dT\frac{dx}{dt}
$$

where $dT$ is the time step. In this article, it is 10 ms. 

The GNU Octave function implementing this state-space model and updating its states is:

```
function x=Generator(x,dT,P,Kp,Ki,T,H,Pref,D)
  e=1-x(1)+D*(Pref-x(3));
  y=x(2)+Kp*e;
  x_der=x*0;
  x_der(1)=(x(3)-P)/(2*max([0.01 x(1)])*H);# avoid division by zero
  x_der(2)=Ki*e;
  x_der(3)=(y-x(3))/T;
  x=x+dT*x_der;
end
```

## Discrete dynamic system model

The control is discrete because its output $P_{ref}$ is updated once per $N$ time steps during simulation of the continuous system. Its input $\omega$ is sampled at the same instants. Thus, the sampling period $T_s=NdT$. The equation of the PI-controller output is as follows:

$$
P_{ref} = x_d + K_{pd} (\omega_{ref} - x_1)
$$

where $x_d$ is the discrete state of the PI-controller integrator, $K_{pd}$ and $K_{id}$ are the proportional and integral gains, respectively. The discrete state update can be written as: 

$$
x_d[t+T_s]=x_d[t]+T_s K_{id} (\omega_{ref} - x_1)
$$

The GNU Octave function implementing this model is:

```
function [xd,Pref]=SecondaryControl(xd,Ts,w,Kpd,Kid,wref)
  Pref=xd+Kpd*(wref-w);
  xd=xd+Ts*Kid*(wref-w);
end
```

## Time domain response of the dynamic system

The time domain response of the described system will serve as a reference for further small-signal stability analysis. For the combined simulation of the continuous and discrete systems, both functions derived above *Generator* and *SecondaryControl* will be executed under one common function *OneSamplingPeriod*:

```
function x = OneSamplingPeriod(x, dT, Ts, P, Kp, Ki, T, H, D, Kpd, Kid, wref)
  [x(4,:), Pref] = SecondaryControl(x(4,end), Ts, x(1,end), Kpd, Kid, wref);
  for ii = 1:size(x,2)
    if ii==1
      x(1:3,ii) = Generator(x(1:3,end), dT, P, Kp, Ki, T, H, Pref, D);
    else
      x(1:3,ii) = Generator(x(1:3,ii-1), dT, P, Kp, Ki, T, H, Pref, D);
    end
  end
end
```

The function is called once per sampling period $T_s$ and the discrete system is updated once, whereas the continuous system is updated $N$ times. For convenience, the function stores the system states in a 4-by-$N$ matrix as follows: 

$$
\begin{bmatrix}
x_1[dT] & x_1[2dT] & x_1[3dT] & ... & x_1[NdT] \\\\
x_2[dT] & x_2[2dT] & x_2[3dT] & ... & x_2[NdT] \\\\
x_3[dT] & x_3[2dT] & x_3[3dT] & ... & x_3[NdT] \\\\
x_d & x_d & x_d & ... & x_d
\end{bmatrix} 
$$

Here, rows 1-3 evolve over one sampling period $T_s$, while row 4 holds the updated secondary-controller integral state. The initial states for the period are taken from the last column of the preceding period.

For the nominal-speed equilibrium with $\omega_{ref}=1$ and a constant load $P$, the states are: $x_1=1$, $x_2=x_3=x_d=P$. 

The GNU Octave code below executes the time domain simulation with all required input parameters initialized. The states are initialized to the equilibrium point with $P=0$. In the simulation, the generator is connected to the load with $P=1$ pu at time 0 s.

```
dT=0.01;
Ts=10*dT;
Kp=1;
Ki=50;
T=0.05;
H=1.5;
wref=1;
D=0.04;
Kpd=20;
Kid=5;
P=1;

x=zeros(4,round(Ts/dT));
x(1,end)=1;
w=[];
for ii=1:round(30/Ts)
  x = OneSamplingPeriod(x, dT, Ts, P, Kp, Ki, T, H, D, Kpd, Kid, wref);
  w=[w x(1,:)];
end
```

The figure below demonstrates the result for the three cases:
 - without the secondary control (the blue line),
 - with the secondary control and $T_s=dT$ (the red line),
 - and $T_s=10dT$ (the green line).

![speed](/images/eigenvalues-discrete-control/speed.png)  
*Figure 2: Generator speed dynamics without secondary discrete control and with (cases $T_s=dT$ and $T_s=10dT$).*

The case without secondary control illustrates why it is usually applied in practice: the generator speed is below 1 pu. 

For the following analysis, it is important to note:
 - The cases with the secondary control exhibit generator speed oscillations after the event. 
 - With $N=10$, the oscillations attenuate much slower. 
 - Frequencies of the oscillations are close to each other and are around 0.87 Hz (the time span between the first peaks is taken).
 - The transient response also contains aperiodic components (visible as slowly varying offsets).

 **Note:** A 1 pu load step is not a small-signal disturbance. Smaller steps (e.g. 0.001 pu) show similar qualitative behavior and are therefore not shown. The eigenvalue analysis itself is performed around the $P=1$ pu equilibrium. 

## Approach for eigenvalue calculation

The continuous system is described by $\dot{x} = f(x,u)$, where $x$ is the vector of states, $u$ is the vector of inputs, and $f$ defines the state derivatives. For small-signal analysis, the system is linearized around an equilibrium point ($x_0, u_0$), resulting in:

$$
\dot{\delta x} = A\delta x + B\delta u
$$

Here, $\delta x$ and $\delta u$ represent small deviations from the equilibrium, and $A$ is the Jacobian matrix of the state derivatives with respect to the states, evaluated at that equilibrium. So, 

$$
A=\left.\frac{\partial f}{\partial x}\right|_{x=x_0,u=u_0} 
$$

As mentioned, this instantaneous Jacobian does not describe the complete sampled system. Let us establish the proposed approach. 

For a continuous linear system with constant $A$, the free response is: 

$$
\delta x(t)=e^{At}\delta x(0)
$$

For the sampled system, define the one-period state-transition map $g$ and its linearization $M$ around the equilibrium. Here, $x$ includes both the continuous generator states and the discrete secondary-controller state: 

$$
x[t+T_s]=g(x[t]), \qquad \delta x[t+T_s]\approx M\delta x[t]
$$

The matrix $M$ captures one secondary-control update and the subsequent $N$ generator integration steps. For a continuous linear system, the state-transition matrix over the time interval $T_s$ is $e^{AT_s}$. This follows directly from the solution of the linear differential equation presented above. For the sampled closed-loop system, we instead calculate $M$ directly. Its eigenvalues $\mu$ are related to equivalent continuous-time eigenvalues $\lambda$ by: 

$$
\mu=e^{\lambda T_s} \qquad \Rightarrow \qquad \lambda=\frac{\log(\mu)}{T_s}
$$

The matrix $M$ is the Jacobian of the one-period state-transition map $g$ with respect to the initial states. It can be evaluated numerically, column by column, using central differences:

$$
M_{:,i}\approx\frac{g(x_0+\epsilon e_i)-g(x_0-\epsilon e_i)}{2\epsilon}
$$

where $e_i$ is the unit vector for state $i$. We then calculate the eigenvalues of $M$ and convert them to equivalent continuous-time values. The complex logarithm returns a phase angle between $-\pi$ and $\pi$. Therefore, the calculated oscillation frequencies are limited to the Nyquist frequency, $1/(2T_s)$, and higher frequencies may be incorrectly identified due to aliasing.

Thus, instead of linearizing the instantaneous state derivatives $\dot{x}$, we linearize the complete state evolution over one sampling period $T_s$.

## Results

The GNU Octave code implementing the described approach is shown below. The same function *OneSamplingPeriod* is reused as the map $g$. The states are pre-initialized to the equilibrium point with $P=1$.

```
x=ones(4,round(Ts/dT));
M = zeros(4,4);
eps = 1e-6;
for ii = 1:4
  dx = x*0;
  dx(ii,end) = eps;
  xp = OneSamplingPeriod(x+dx, dT, Ts, P, Kp, Ki, T, H, D, Kpd, Kid, wref);
  xm = OneSamplingPeriod(x-dx, dT, Ts, P, Kp, Ki, T, H, D, Kpd, Kid, wref);
  M(:,ii) = (xp(:,end)-xm(:,end))/(2*eps);
endfor

mu = eig(M);
lambda = log(mu)/Ts
frequency = abs(imag(lambda))/(2*pi)
damping = -real(lambda)./abs(lambda)
```

The following equivalent continuous-time eigenvalues and modal properties are obtained:

| Case | Eigenvalue | Frequency, Hz | Damping |
| ---  | ---        | ---           | ---     |
| $N=1$ | -21.94+0i | 0 | 1 |
| | -0.34+5.5i | 0.88 | 0.06 |
| | -0.34-5.5i | 0.88 | 0.06 |
| | -0.11+0i | 0 | 1 |
| $N=10$ | -23.04+0i | 0 | 1 |
| | -0.076+5.38i | 0.86 | 0.014 |
| | -0.076-5.38i | 0.86 | 0.014 |
| | -0.11+0i | 0 | 1 |

and the following can be concluded: 
 - All equivalent continuous-time eigenvalues lie in the left half-plane, indicating local small-signal stability - the same is seen from the time domain simulations as attenuating oscillations. 
 - Both aperiodic and periodic modes are present (also confirmed by the time domain simulations).
 - The oscillatory mode has a frequency of 0.86-0.88 Hz, close to the approximately 0.87 Hz observed in the time-domain response. Aperiodic modes have zero oscillation frequency. 
 - For the case with $N=10$, the damping ratio is approximately 4.3 times smaller than for the case with $N=1$ that is seen as slower oscillation decay in the time domain. 

## Conclusion

The described approach captures the dynamics of the continuous and discrete systems that is confirmed by comparing the time domain simulations and the obtained eigenvalues. A practical benefit is the possibility of assessing PI-controller tuning without running a time-domain simulation for every parameter set. 

This analysis has the same local linearization limitations as conventional small-signal stability analysis, especially for large disturbances and strongly nonlinear behavior. Moreover, the sampling time $T_s$ imposes limitations on frequency range that can be analyzed (up to the Nyquist frequency $1/(2T_s)$ for the principal logarithm).
 