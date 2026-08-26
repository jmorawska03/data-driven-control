# Data- and Learning-Based Control Labs

A collection of MATLAB laboratory assignments developed for the Data- and Learning-Based Control course. The repository contains implementations of data-driven control methods, including Virtual Reference Feedback Tuning (VRFT) and simulation using Willems' Fundamental Lemma.

## Technologies and Environment

* **Language:** MATLAB
* **Control Methods:** Virtual Reference Feedback Tuning (VRFT), Willems' Fundamental Lemma, Data Informativity, LQR, Policy Iteration & Q-Learning, GP-MRAC.
* **Optimization:** YALMIP with SeDuMi
* **Visualization:** MATLAB plotting tools

## Implemented Labs

**Lab 1: Virtual Reference Feedback Tuning (VRFT)**

* **Description:** Direct data-driven controller design method based on Campi, Lecchini, Savaresi (Automatica, 2002). Uses input-output data from a discrete-time plant to compute controller parameters without identifying the plant model.
* **Mechanics:** A virtual reference is reconstructed from measured output via the inverse reference model; controller parameters are then estimated by least squares on filtered input/error signals.
* **Evaluation:** Compares the resulting closed loop against the desired model using Bode plots, step response, and squared-error performance index.

**Lab 2: Willems' Fundamental Lemma — Data-Based Simulation**

* **Description:** Data-driven simulation of a discretized mechanical system using only measured input-output trajectories, without an explicit model.
* **Mechanics:** Builds block Hankel matrices from collected data, verifies persistent excitation via rank check, and computes a coefficient vector to reconstruct output trajectories for new inputs.
* **Evaluation:** Compares data-based output against the true system response, plotting both signals and the simulation error.

**Lab 3: Data Informativity**

* **Description:** Analyzes whether a measured state-input dataset from a discrete-time batch reactor system is sufficiently informative to solve various data-driven control problems, without ever identifying the system explicitly.
* **Mechanics:** Builds Hankel matrices from state/input data and checks rank-based conditions for informativity, controllability, and stabilizability. Formulates and solves LMI feasibility problems and for the Linear Quadratic Regulator (LQR) problem.
* **Evaluation:** Reports informativity verdicts for each property, and where feasible, recovers the identified/stabilizing/LQR-optimal gain directly from data and compares it against the model-based LQR solution.

**Lab 4: Reinforcement Learning for Control**

* **Description:** Compares model-based and data-driven (reinforcement learning) approaches to computing the optimal LQR state-feedback gain for a discrete-time batch reactor system.
* **Mechanics:** An initial stabilizing gain is obtained via data-driven dead-beat design. Three iterative algorithms are then implemented and compared: model-based policy iteration, on-policy Q-learning (solving the Bellman equation from closed-loop trajectories with added excitation noise), and off-policy Q-learning (reusing a single off-policy dataset via a Lyapunov-equation-based update).
* **Evaluation:** Compares the resulting gains and computation times of policy iteration, on-policy Q-learning, and off-policy Q-learning against the model-based LQR solution.

**Lab 5: Gaussian Process Regression**

* **Description:** Uses Gaussian process regression to learn an unknown nonlinear function from noisy sampled data, including quantified prediction uncertainty.
* **Mechanics:** Computes the posterior mean and covariance using a squared exponential kernel, with hyperparameters either fixed or optimized by maximizing the log marginal likelihood.
* **Evaluation:** For several hyperparameter settings, plots the true function, the mean prediction, sampled posterior functions, the measured data points, and a ±2σ confidence band.

**Lab 6: Neural Network Function Approximation**

* **Description:** Trains a single-hidden-layer neural network to approximate a nonlinear multivariable function from noisy input-output samples.
* **Mechanics:** Implements gradient-descent training from scratch, computing the ReLU gradient manually and iteratively updating the weight matrix until convergence.
* **Evaluation:** Compares surface plots of the true function and the trained network's output over a 2D input grid.
