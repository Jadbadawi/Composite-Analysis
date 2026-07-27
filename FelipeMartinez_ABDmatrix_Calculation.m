%{
         [ABD] & [abd] Matrix calculator

************   ´◔‿ゝ◔`)━☞   READ ME! **************************************
*                                                                         *
*_____________________ WHAT DOES IT CAN DO ____________________________   *
* Calculates the ABD matrix of a composite formed by a stack of plys      *
* The number of plys isn't limited so you can use two or even thousands   *
*                                                                         *
*__________________ WHAT DOES THE CODE NEEDS _____________________________*
* 1.To replace the material mechanical properties values by what you need *
*  (calculations for a Glass-Vinylester composite is performed by default)*
* 2.Change the layers orientation by the ones you need                    *
* 3.Select your layer thickness
* 4.Have FUN :D                                                           *
                        THANKS FOR  DOWNLOAD
***************************************************************************
 %}

clear;close all; clear all; clc;

% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

% MECHANICAL PROPERTIES DECLARATION

        %(Glass-VE)
         El = 31161      ;   % [ MPA ]
         Et = 7452       ;   % [ MPA ]
        Glt = 2738       ;   % [ MPA ]
        vlt = 0.3397     ;   % [ MPA ]
        vtl = vlt*(Et/El);   % [ MPA ]
        
% ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~  

% LAYER ORIENTATION

orientations = [70 80 0 10]; % [ ° ]

layers = length(orientations); % number of layers

thickness = 0.2 ; % [ mm ]

% ------------------------------------------------------------------
% Calculations of [S]  &   [Q] matrix in principal axes
s11=1/El;   s12=-vtl/Et;    s21=-vlt/El;    s22=1/Et;   s66=1/Glt;

Slt=[s11    s12     0;
     s21    s22     0;
     0      0       s66];
 
Qlt = inv(Slt);

q11 = Qlt(1,1);     q12 = Qlt(1,2);     q13 = Qlt(1,3);
q21 = Qlt(2,1);     q22 = Qlt(2,2);     q23 = Qlt(2,3);
q31 = Qlt(3,1);     q32 = Qlt(3,2);     q33 = Qlt(3,3);

% -------------------------------------------------------------------
h = zeros (layers+1);
h(layers+1) = layers*thickness/2; 
qbarK = zeros(3*layers,3);

for k = 1 : layers % Transformation of the reduced stiffness matrix
    c = cosd(orientations(k));
    s = sind(orientations(k));
    
    qactual = zeros(3,3); % Reduced stiffness matriz of the layer number 'k'
    
    qactual(1,1) = q11*c^4+q22*s^4+s*c*(s*c*(q21+q12+4*q33)+c^2*(2*q31+2*q13)+s^2*(2*q32+2*q23));
    qactual(1,2) = q12*c^4+q21*s^4+s*c*(s*c*(q11+q22-4*q33)+c^2*(2*q32-2*q13)+s^2*(2*q31-2*q23));
    qactual(1,3) = s*c*(s*c*(-2*q31+2*q32)+c^2*(-q11+q12)+s^2*(-q21+q22))+(c^2-s^2)*(q13*c^2+q23*s^2+2*q33*s*c);
    qactual(2,1) = q21*c^4+q12*s^4+s*c*(s*c*(q11+q22-4*q33)+c^2*(-2*q31+2*q23)+s^2*(-2*q32+2*q13));
    qactual(2,2) = q22*c^4+q11*s^4+s*c*(s*c*(q21+q12+4*q33)+c^2*(-2*q32-2*q23)+s^2*(-2*q31-2*q13));
    qactual(2,3) = s*c*(s*c*(2*q31-2*q32)+c^2*(-q21+q22)+s^2*(-q11+q12))+(c^2-s^2)*(q13*s^2+q23*c^2-2*q33*s*c);
    qactual(3,1) = s*c*(s*c*(-2*q13+2*q23)+c^2*(-q11+q21)+s^2*(-q12+q22)+2*q33*(c^2-s^2))+(c^2-s^2)*(q31*c^2+q32*s^2);
    qactual(3,2) = s*c*(s*c*(2*q13-2*q23)+c^2*(-q12+q22)+s^2*(-q11+q21)-2*q33*(c^2-s^2))+(c^2-s^2)*(q31*s^2+q32*c^2);
    qactual(3,3) = s*c*(s*c*(q11-q21-q12+q22)+(c^2-s^2)*(-q31+q32-q13+q23))+q33*(c^2-s^2)^2;
   
    qbarK([3*k-2:3*k],[1:3])=qactual([1:3],[1:3]); % Kepts the actual reduced stiffness matrix
    h(k)=(k-layers/2-1)*thickness; % Layer position

end
A = zeros(3);   B = zeros(3);   D = zeros(3);

for i=1:3 % Sum of the products (Qij)[z(k)²-z(k-1)²] cycle
    for j=1:3
            qactual([1:3],[1:3])=qbarK([1:3],[1:3]);
            A(i,j) = qactual(i,j) * (h(2) - h(1));
            B(i,j) = 1/2*(qactual(i,j) * (h(2)^2 - h(1)^2));
            D(i,j) = 1/3*(qactual(i,j) * (h(2)^3 - h(1)^3));
            
         for k = 2 : layers
            qactual([1:3],[1:3]) = qbarK( [3*k-2:3*k] , [1:3] );
            A(i,j) = qactual(i,j) * (h(k+1) - h(k)) + A(i,j);
            B(i,j) = 1/2*(qactual(i,j) * (h(k+1)^2 - h(k)^2)) + B(i,j);
            D(i,j) = 1/3*(qactual(i,j) * (h(k+1)^3 - h(k)^3)) + D(i,j);    
         end
    end
end

ask2usr = input('Want to display isolated A, B, D matrices? (y/n)  ','s');
if ask2usr =='y'
    disp(' ');
    disp('  DONE (☞ﾟ∀ﾟ)☞');
    A
    B
    D
else
    disp(' ');
    disp('  DONE (☞ﾟ∀ﾟ)☞');disp(' ');
end

disp('_____________________________________________________________________________________________'); disp(' ');  
ABD = [A,B;B,D]
disp('_____________________________________________________________________________________________'); disp(' ');               
abd = inv(ABD)
disp('_____________________________________________________________________________________________'); disp(' ');  
disp(' ');
msg1 = '(The [ABD] & [abd] matrices results have been compared with the eLamx v2.6 software)';msg2 = ' For any questions or further support pls comment';disp(msg1);disp(msg2);