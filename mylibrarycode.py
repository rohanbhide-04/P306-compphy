#Library of functions needed till endsem, #Rohan Bhide, Roll No. 2311143

#linear congruential generator
def readmatrix(filename):
    with open(filename, 'r') as f:
        matrix = []
        for line in f:
            row = [float(num) for num in line.strip().split()]
            matrix.append(row)
        return matrix
    
def lcg(xi,c,a,m,leng): # function which takes 5 values, 3 parameters, initial value and n
  l=[xi]
  rer = []
  def itr_func(k):
      b = (a*k + c)%(m)
      return b

  for i in range(1,leng):
    l.append(itr_func(l[i-1]))
  for i in range(0,len(l)):
     rer.append(l[i]/m)

  return rer

x = [[1,2],[1,3]] 
y = [2,3]

def readmatrix(filename):
    with open(filename, 'r') as f:
        matrix = []
        for line in f:
            row = [float(num) for num in line.strip().split()]
            matrix.append(row)
        return matrix
    
matrix_a = readmatrix("mata.txt")
vector_b = readmatrix("vecb.txt")

#Gauss Jordan elimination

def augmentar(a,b):
  for i in range(0,len(a)):
     t = b[i]
     a[i].append(t)
  return a

f = augmentar(matrix_a,vector_b)

print(type("3"))
def gjm(l):
  for i in range(len(l[0])):
      r = l[0][i] 
      l[0][i] = l[1][i]
      l[1][i] = r

  for i in range(0,len(l[0])-1):
    l[0][i] = float(l[0][i])/3

  j = float(l[0][len(l[0])-1][0])/3
  l[0][len(l[0])-1][0] = j

  for i in range(0,len(l[0])-1):
     l[2][i] = l[2][i]-l[0][i]

  l[2][len(l[0])-1][0] = l[2][len(l[0])-1][0] - l[0][len(l[0])-1][0]

  for i in range(0,len(l[1])-1):
    l[1][i] = float(l[1][i])/2

  j = float(l[1][len(l[0])-1][0])/2
  l[1][len(l[0])-1][0] = j

  for i in range(0,len(l[0])-1):
     l[0][i] = l[0][i]+ (l[1][i]/3)

  l[0][len(l[0])-1][0] = l[0][len(l[0])-1][0] + l[1][len(l[0])-1][0]/3 

  for i in range(0,len(l[0])-1):
     l[2][i] = l[2][i] + 2*(l[1][i])/(3) 

  l[2][len(l[0])-1][0] = l[2][len(l[0])-1][0] + 2*(l[1][len(l[0])-1][0])/(3)

  for i in range(0,len(l[1])-1):
    l[2][i] = float(l[2][i])/4

  j = float(l[2][len(l[0])-1][0])/4
  l[2][len(l[0])-1][0] = j

  for i in range(0,len(l[0])-1):
     l[1][i] = l[1][i] - 2.5*(l[2][i])

  l[1][len(l[0])-1][0] = l[1][len(l[0])-1][0] - 2.5*(l[2][len(l[0])-1][0])

  for i in range(0,len(l[0])-1):
     l[0][i] = l[0][i] - 1.5*(l[2][i])

  l[0][len(l[0])-1][0] = l[0][len(l[0])-1][0] - 1.5*(l[2][len(l[0])-1][0])
  
  

#question 2

m_a = readmatrix("mat A.txt")
v_b = readmatrix("mat_b.txt")

h = augmentar(m_a,v_b)
      
def gjm_2(v):

#convert into last list [] into string
    for r in range(len(v)):
        v[r][-1] = v[r][-1][0]

    rows = len(v)
    cols = len(v[0])

    for i in range(rows):

        pivot = v[i][i]
        if pivot == 0:
          print("Zero pivot")

        for j in range(i, cols):
          v[i][j] /= pivot

        for k in range(rows):
          if k != i:
            factor = v[k][i]
            for j in range(i, cols):
              v[k][j] -= factor * v[i][j]

    solution = []
    for i in range(rows):
      solution.append(v[i][-1])

    return "solution of the linear equations are " + str(solution)

      
#LU decomposition

def lu_decom(a,n):

    l = [[0 for _ in range(n)] for _ in range(n)]
    u = [[0 for _ in range(n)] for _ in range(n)]

    for i in range(n):
        for j in range(i, n):
            sum_val = 0
            for k in range(i):
                sum_val += l[i][k]*u[k][j]
            u[i][j] = a[i][j]-sum_val

        for j in range(i, n):
            if i == j:
                l[i][i] = 1
            else:
                sum_val = 0
                for k in range(i):
                    sum_val += l[j][k]*u[k][i]
                l[j][i] = (a[j][i]-sum_val)/u[i][i]

    return l, u

#Root finding 


#code for bracketing
#all functions take 3 inputs, the intervals and function for which we want to find the root

def brack(a,b,f):
    if f(a)*f(b) < 0:
        return a,b
    else:
        while f(a)*f(b) >= 0:
            if abs(f(a)) < abs(f(b)):
                a = a - (0.1*(b-a))
            else:
                b = b + (0.1*(b-a))
        return a,b


#code for Bisection method
def bisec(x,y,f):
    e = 0.000001  #tolerence defined
    d = 0.000001  
    for i in range(1000):
        c = 0.5 * (x + y)  # defining a c  
        if abs(f(c)) < d or abs(x-y) < e:
            con = i + 1
            return c, con
        if f(c) * f(y) < 0:
            x = c
        else:
            y = c
    

#code for Regula Falsa Method
def regfa(x,y,f):
    e = 0.000001  #tolerance defined
    d = 0.000001  
    for i in range(1000):
        c = y - (((y-x)*f(y))/(f(y) - f(x))) # defining c 
        con = i + 1 
        if abs(f(c)) < d or abs(x-y) < e:
            return c, con
        if f(c) * f(y) < 0:
            x = c #updating c
        else:
            y = c #updating c
    
#code for Newton Raphson Method

def newrap(f,g):
    e = 0.000001 #tolerance defined
    d = 0.000001
    x = [0.1] #initial value
    r = 0
    for i in range(0,1000):
        r = x[i] - f(x[i])/g(x[i]) # x(n+1) = xn - f(xn)/f'(xn)
        x.append(r)
        if abs(x[i+1] - x[i]) < e and f(x[i+1]) < d:
            sol = float(x[i+1])
            con = i+1
            break
    return sol, con
   
#code for Fixed Point Method

def fixp(f,g):
    e = 0.000001
    d = 0.000001
    x = [1.5] #initial value
    r = 0
    for i in range(0,1000):
        r = g(x[i])  # x(n+1) = g(x)
        x.append(r)
        if abs(x[i+1] - x[i]) < e and f(x[i+1]) < d:
            sol = x[i+1]
            con = i+1
            break
    return sol, con

#code for multivariable equations

def fpm(m):
    e = 0.000001
    sol1 = [1.5] #initializing solutions
    sol2 = [1.5]
    sol3 = [1.5]
    solution = 0
    for i in range(1000):
        r = m[0](sol1[i], sol2[i], sol3[i])
        sol1.append(r)
        r = m[1](sol1[i+1], sol2[i], sol3[i])
        sol2.append(r)
        r = m[2](sol1[i+1], sol2[i+1], sol3[i])
        sol3.append(r)   
        d = (sol1[i+1] - sol1[i])**2 + (sol2[i+1] - sol2[i])**2 + (sol3[i+1] - sol3[i])**2
        f = sol1[i+1]**2 + sol2[i+1]**2 + sol3[i+1]**2
        if d/f < e: # checking tolerence
            solution = [sol1[i+1], sol2[i+1], sol3[i+1]]
            break
    return solution

#Guass jordan method which returns solution

def g_j(A, b):
    n = len(A)
    aug = []
    for i in range(n):
        row = A[i] + [b[i]]  
        aug.append(row)  
 
    for i in range(n):
        pivot = aug[i][i]
        if pivot == 0:
            raise ValueError("Zero pivot encountered!")

        for j in range(i, n+1):
            aug[i][j] /= pivot

        for k in range(n):
            if k != i:
                factor = aug[k][i]
                for j in range(i, n+1):
                    aug[k][j] -= factor * aug[i][j]

    return [aug[i][-1] for i in range(n)]


def nrm(ja,fu): #(takes inputs of the jacobain and function vector)
    e = 0.000001
    sol1 = [1.5] #initializing solutions
    sol2 = [1.5]
    sol3 = [1.5]
    solution = 0
    for i in range(0,1000):
        x1, x2, x3 = sol1[i], sol2[i], sol3[i]
        f = [-fu[0](x1, x2, x3),
             -fu[1](x1, x2, x3),
             -fu[2](x1, x2, x3)]
        j = ja(x1, x2, x3)
        dx = g_j(j, f) # xi+1 - x i = -J^-1*f
        new_x1, new_x2, new_x3 = x1 + dx[0], x2 + dx[1], x3 + dx[2]
        sol1.append(new_x1)
        sol2.append(new_x2)
        sol3.append(new_x3)
        d = dx[0]**2 + dx[1]**2 + dx[2]**2
        s = new_x1**2 + new_x2**2 + new_x3**2
        if d / s < e:
            solution = [new_x1, new_x2, new_x3]
            break

    return solution

#Laguiree's Method

import numpy as np
def lag(l,t):
    r = [t]
    for j in range(0,10000):
        lf = []
        ls = []
        for i in range(1,len(l)):
            lf.append(l[i]*(i))
        for i in range(1,len(lf)):
            ls.append(lf[i]*i)
        sum1 = 0 # P
        for i in range(0,len(l)):
            sum1 = sum1 + l[i]*(r[j]**i)
        sum2 = 0 # P' (first derivative)
        for i in range(0,len(lf)):
            sum2 = sum2 + lf[i]*(r[j]**i)
        sum3 = 0 # P'' (second derivative)
        for i in range(0,len(ls)):
            sum3 = sum3 + ls[i]*(r[j]**i)

        g = sum2/sum1 
        h = g**2 - sum3/sum1
        n = len(l) - 1
        aone = n/ ( g + float(np.sqrt((n-1)*(n*h - g**2)))) 
        atwo = n/ ( g - float(np.sqrt((n-1)*(n*h - g**2)))) 
        if abs(aone) < abs(atwo):
            r.append(r[j]-aone)
        else:
            r.append(r[j]-atwo)
        if abs(r[-1] - r[-2]) < 0.00000001 and sum1 < 0.0001: # tolerence
            sol = r[-1]
            break
    return sol

def syd(l,r):
    solutions = []
    solutions.append(lag(l,r))
    sd = []
    rev = []
    for i in range(0,len(l)):
        rev.append(l[-1-i])
    sd.append(rev[0])
    for i in range(0,len(rev)-1):
        sd.append(lag(l,r)*sd[i] + rev[i+1])
    sd = sd[:-1]
    sd.reverse()
    if len(sd) > 2:
        solutions += syd(sd,r) 
    else:
        solutions.append(-sd[1]) 
    return solutions


#missed (Assignment 4 & 5)

import numpy as np

#code for making diagonal dominant in Jacobi method
def diag_dom_jacobi(A, b):

    n = len(A)
    for i in range(n):
        max_row = i
        max_val = abs(A[i][i])
        for r in range(i, n):
            if abs(A[r][i]) > max_val:
                max_val = abs(A[r][i])
                max_row = r

        if i != max_row:
            A[i], A[max_row] = A[max_row], A[i]
            b[i], b[max_row] = b[max_row], b[i]

    return A, b

def jacobi(A, b):
    n = len(A)
    norm_b = []
    e = 0.0000000001
    for row in b:
        if isinstance(row, list):
            norm_b.append(row[0])
        else:
            norm_b.append(row)
    b = norm_b

    A,b = diag_dom_jacobi(A, b)

    x = []
    for i in range(n):
        x.append(0.0)

    for _ in range(0,1000):
        new_x = x.copy()
        for i in range(n):
            if A[i][i] == 0:
                raise ZeroDivisionError(f"Zero on diagonal at row {i}")
            row_sum = 0.0
            for j in range(n):
                if j != i:
                    row_sum += A[i][j] * x[j]

            new_x[i] = (b[i] - row_sum) / A[i][i]

        max_change = max(abs(new_x[i] - x[i]) for i in range(n))
        if max_change < e:
            return new_x

        x = new_x

    print("Jacobi did not converge")
    return x
#code for making diagonal dominant in Gauss-Seidel Method method

def make_diagonally_dominant_gs(A, b):
    A = np.array(A, dtype=float)
    b = np.array(b, dtype=float).flatten()
    n = len(A)

    for i in range(n):
        max_row = i
        max_val = abs(A[i][i])
        for r in range(i, n):
            if abs(A[r][i]) > max_val:
                max_val = abs(A[r][i])
                max_row = r

        if i != max_row:
            A[[i, max_row]] = A[[max_row, i]]
            b[i], b[max_row] = b[max_row], b[i]

    return A, b

def gauss_seidel(A, b):
    e  = 0.0000000001
    A, b = make_diagonally_dominant_gs(A, b)
    n = len(A)
    x = []
    for i in range(n):
        x.append(0.0)   

    for _ in range(1000):
        new_x = np.copy(x)

        for i in range(n):
            if A[i][i] == 0:
                raise ZeroDivisionError(f"Zero on diagonal at row {i}")
            
            sum_before = np.dot(A[i,:i], new_x[:i])

            sum_after = np.dot(A[i,i+1:], x[i+1:])

            new_x[i] = (b[i]-sum_before-sum_after)/A[i][i]

        diff_norm = np.linalg.norm(new_x - x, ord=np.inf)
        if diff_norm < e:
            return new_x.tolist()

        x = new_x
    print("Gauss-Seidel did not converge")
    return x.tolist()

#function which does cholesky_decomposition

def cholesky_decomposition(A):

    A = np.array(A, dtype=float)   # assume real for simplicity
    n = A.shape[0]
    L = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1):
            s = np.dot(L[i, :j], L[j, :j])
            if i == j:  
                L[i, j] = np.sqrt(A[i, i] - s)
            else:       
                L[i, j] = (A[i, j] - s) / L[j, j]
    return L


def cholesky_solve(A, b):
    #decomposed
    L = cholesky_decomposition(A)
    n = len(b)

    #Forward substitution
    y = np.zeros(n)
    for i in range(n):
        s = np.dot(L[i,:i], y[:i])
        y[i] = (b[i] - s) / L[i, i]

    #Backwards substitution
    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        s = np.dot(L[i+1:, i], x[i+1:])
        x[i] = (y[i] - s) / L[i, i]

    return x

         
      
      
