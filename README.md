# Ejector Design – Adiabatic Gaseous Ejector Simulation

## Project Overview
This project focuses on the design and analysis of an adiabatic gaseous ejector using MATLAB and ANSYS Fluent.

A MATLAB program was developed to model the ejector flow with friction, incorporating the converging section, throat, and diverging section.

## Project Objective
- To calculate the thermodynamic properties and geometrical parameters of a gaseous ejector.
- To study the interaction between primary and secondary flows.
- To understand the pressure drop and mixing process inside the ejector.

## Working Principle
The primary fluid enters through the primary inlet and accelerates through the converging section, resulting in a pressure drop. This facilitates the suction of the secondary fluid through the secondary inlet.

Both streams mix inside the ejector, and the mixed flow passes through the diverging section towards the outlet.

## Geometry

![Ejector Geometry](Ejector_Geometry.png)

*Figure: Three-dimensional geometry of the gaseous ejector.*

## Project Files
- `Equation_solver__jet_pump_2.m.txt` – MATLAB program for ejector calculations.
- `Ejector_Geometry.png` – Ejector geometry representation.

## Software Used
- MATLAB
- ANSYS Fluent

## Project Status
MATLAB modelling was developed for the gaseous ejector, and the results were validated against ANSYS Fluent simulations, showing minimal deviation.
