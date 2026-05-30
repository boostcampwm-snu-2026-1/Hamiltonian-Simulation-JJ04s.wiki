## 시간 무관 슈뢰딩거 방정식 

슈뢰딩거 방정식을 풀기 위해 유한차분법(Finite Difference Method, FDM)을 사용한다.

유한차분법에서는 미분을 

$$
\frac{dy}{dx} \approx \frac{f(x + h) - f(x)}{h}, \quad \frac{d^2y}{dx^2} \approx \frac{f(x+h) + f(x-h) - 2f(x)}{h^2}
$$

로 근사함으로써 미분방정식을 수치적으로 해석한다.

### 1D space

1D에서 시간 무관 슈뢰딩거 방정식은

$$
-\frac{\hbar^2}{2m}\frac{d^2 \psi}{dx^2} + V(x)\psi(x) = E \psi(x)
$$

로 나타난다. 

1D에서 공간을 $[x_0,\, x_1,\, \cdots,\, x_n], \quad x_i = x_0 + i \frac{x_n - x_0}{n}$으로 나누고, 위 미분 근사식을 이용하면 슈뢰딩거 방정식은 다음과 같은 형태로 나타난다.

$$
-\frac{\hbar^2}{2m}\frac{\psi_{i+1} + \psi_{i-1} - 2\psi_i}{h^2} + V_i \psi_i = E \psi_i, \quad i = 1,2,\cdots,n-1
$$

where
- $\psi_i = \psi(x_i)$
- $V_i = V(x_i)$
- $h = \frac{x_n - x_0}{n}$

이때 파동함수는 보통 정규화가 가능해야 하므로 $\psi_0 = \psi_n = 0$의 경계조건을 추가한다.

방정식이 모두 선형적이므로 방정식 시스템은 다음과 같은 고윳값 문제로 변형된다.

$$
\begin{bmatrix}
2\alpha + V_1 & -\alpha & 0 & \cdots & 0 & 0 \\
-\alpha & 2\alpha+V_2 & -\alpha & \cdots & 0 & 0 \\
0 & -\alpha & 2\alpha+V_3 & \cdots & 0 & 0 \\
\vdots & & & \ddots & & \vdots \\
0 & 0 & 0 & \cdots & 2\alpha+V_{n-2} & -\alpha \\
0 & 0 & 0 & \cdots & -\alpha & 2\alpha+V_{n-1}
\end{bmatrix} \begin{bmatrix}
\psi_1 \\ 
\psi_2 \\ 
\psi_3 \\
\vdots \\
\psi_{n-2} \\
\psi_{n-1}
\end{bmatrix} = E \begin{bmatrix}
\psi_1 \\
\psi_2 \\
\psi_3 \\
\vdots \\
\psi_{n-2} \\
\psi_{n-1}
\end{bmatrix}
$$

where
- $\alpha = \frac{\hbar^2}{2mh^2}$

이는 삼중대각 구조를 가지므로 보다 효율적으로 고윳값과 고유벡터를 계산할 수 있다.

본 프로젝트에서는 수치 고윳값 계산 알고리즘을 이용하여 가장 낮은 에너지 준위들과 대응하는 파동함수를 계산한다.

### 2D space

## 시간 진화 슈뢰딩거 방정식

### 1D space

### 2D space