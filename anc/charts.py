"""Matrix checks for the two phase conventions and the alternating map."""
from sympy import Matrix, symbols, cancel

def check():
    z,u=symbols('z u', positive=True)
    S,C=2*z/(1+z*z),(1-z*z)/(1+z*z)
    L=Matrix([[2*S*S-1,-2*S*C],[2*S*C,2*S*S-1]])  # -exp(-i epsilon)
    w=Matrix([C,-S])
    e=Matrix([0,1/(2*S)])
    def M(d):
        return Matrix([[1,-1],[d,1-d]])
    def zero(a):
        assert all(cancel(t)==0 for t in a)
    D=4*C*C
    X=Matrix([[C,0],[-C*C/S,1/(2*S)]])
    Y=Matrix([[C,0],[C*C/S,1/(2*S)]])
    zero(X*M(D)-L*X)
    zero(X*Matrix([1,D])-w-2*e)
    zero(Y*Matrix([[1-D,-1],[D,1]])-L*Y)
    zero(Y*Matrix([1,0])-w-2*e)
    zero(Y*Matrix([[1,-1],[0,1]])-L*X)
    v=2-4*S*S/u
    X=Matrix([[C,0],[S-u/(2*S),u/(2*S)]])
    zero(X*M(v)*M(2-u)-L*X)
    zero(X*Matrix([1,v])-w-u*e)
    zero(X*Matrix([0,1])-u*e)
    zero((2*S/(u*C))*Matrix([[S,-C]])*X-Matrix([[1,-1]]))
    print("Two single-sector charts, alternating chart, kick vectors and periods verified.")
