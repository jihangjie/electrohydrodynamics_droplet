%% main script to generate all data and plots for the paper
% Energetic variational formulation for 
% electrohydrodynamics of surfactant-laden droplets (2026)
% 
% by Hangjie Ji and Jian-Guo Liu
%
% 2026.6.5

close all;
clear all;
clc;

disp("Generating Figure 2 ...");
run("Fig2.m");

disp("Generating Figure 3 ...");
run("Fig3.m");

disp("Generating Figure 4a ...");
run("Fig4.m");

disp("Generating Figure 4b ...");
run("Fig4b.m");

disp("Generating Figure 5a ...");
run("Fig5a.m");

disp("Generating Figure 5b ...");
run("Fig5b.m");



