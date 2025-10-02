(* ::Package:: *)

BeginPackage["ScaledRegulaFalsiMethodsPackage`"];


"ScaledRegulaFalsiMethodsPackage \
Contains the implementation of various classical iterative root-finding methods based on the Regula Falsi method. Namely:
	- Regula Falsi
	- Illinois
	- Pegasus
	- Anderson and Bjorck
	- Ford method 4
	- ABI01 method
";


RegulaFalsi::usage = "RegulaFalsi \
	Implements the classical Regula Falsi method.
	Inputs: function, initial interval, number of maximum iterations, function tolerance,
	        interval tolerance, parameterization variable, working precision.
	Outputs: number of iterations, root approximation value, value of the function at the approximation to the root, final interval. 
";


IllinoisMethod::usage = "IllinoisMethod \
	Implements the Illinois method.
	Inputs: function, initial interval, number of maximum iterations, function tolerance,
	         interval tolerance,parameterization variable, working precision.
	Outputs: number of iterations, root approximation value, value of the function at the approximation to the root, final interval. 
";


PegasusMethod::usage = "PegasusMethod \
	Implements the Pegasus method.
	Inputs: function, initial interval, number of maximum iterations, function tolerance,
	         interval tolerance,parameterization variable, working precision.
	Outputs: number of iterations, root approximation value, value of the function at the approximation to the root, final interval. 
";


ABMethod::usage = "ABMethod \
	Implements the Anderson and Bjork method.
	Inputs: function, initial interval, number of maximum iterations, function tolerance,
	         interval tolerance,parameterization variable, working precision.
	Outputs: number of iterations, root approximation value, value of the function at the approximation to the root, final interval. 
";


Ford4::usage = "Ford4 \
	Implements Ford's 4 method.
	Inputs: function, initial interval, number of maximum iterations, function tolerance,
	         interval tolerance,parameterization variable, working precision.
	Outputs: number of iterations, root approximation value, value of the function at the approximation to the root, final interval. 
";


ABI01::usage = "ABI01 \
	Implements the Improved Anderson and Bjork with \[Gamma]=0.1 method.
	Inputs: function, initial interval, number of maximum iterations, function tolerance,
	         interval tolerance,parameterization variable, working precision.
	Outputs: number of iterations, root approximation value, value of the function at the approximation to the root, final interval. 
";


Begin["`Private`"];


InternalScaledMethod[fFunction_, Interval_, NMAX_, fTol_, xTol_, 
					parametrizationVariable_, \[Gamma]_, ReqPrecision_:2 $MachinePrecision] := Block[
			{f, Intervalo=SetPrecision[Interval,ReqPrecision], newPoint, n, fa, fb, fNewPoint, scaleFactor=\[Gamma], temp}, 
			(*Blocked local variables*)
	
	f[x_]:=fFunction/.parametrizationVariable->x;
	
	
	fa=SetPrecision[f[Intervalo[[1]]],ReqPrecision];
	fb=SetPrecision[f[Intervalo[[2]]],ReqPrecision];
		
	For[n=1, n<=NMAX, n++,
		
		
		newPoint=SetPrecision[(Intervalo[[1]] fb - Intervalo[[2]] fa)/(fb - fa), ReqPrecision];
		fNewPoint=SetPrecision[f[newPoint],ReqPrecision];
		
		If[\[Gamma]==-1, scaleFactor=fb/(fb+fNewPoint)]; (*For the Pegasus Method*)
		
		If[\[Gamma]==-2, scaleFactor= If[fNewPoint/fb<1, 1-fNewPoint/fb, 1/2]]; (*For the Anderson and Bjorck Method*)
		
		If[\[Gamma]==-4, scaleFactor=1-fNewPoint/fb-fNewPoint/fa]; (*For Ford's 4 Method*)
		
		If[\[Gamma]==-0.1, 
			temp=Log[2,Abs[Intervalo[[2]]-Intervalo[[1]]]/xTol]//Ceiling; 
			scaleFactor=If[n<temp/3, Max[1-fNewPoint/fb,1/10], 1/10]
			]; (*For ABI01 Method*)
				
		(*The new point will always be in Intervalo[[2]]*)
		If[fNewPoint fb < 0,
			Intervalo[[1]]=Intervalo[[2]];
			fa=fb,
			fa= scaleFactor fa		
		];
		Intervalo[[2]]=newPoint;
		fb=fNewPoint;
		
		If[Abs[f[newPoint]]<fTol || Abs[Intervalo[[2]]-Intervalo[[1]]] < xTol, Break[] ]
	];
	
	Return[{n, newPoint, f[newPoint], Abs[Intervalo[[2]]-Intervalo[[1]]]}]
];


RegulaFalsi[fFunction_, Interval_, NMAX_, fTol_, xTol_, parametrizationVariable_, ReqPrecision_:2*$MinPrecision] := Block[
			{f, Intervalo=Interval, newPoint, n, temp}, 
			(*Blocked local variables*)
	
	f[x_]:=fFunction/.parametrizationVariable->x;
	
	temp=InternalScaledMethod[f[x], Intervalo, NMAX, fTol, xTol, x, 1, ReqPrecision];
	(*If[temp[[1]]==NMAX+1, Print["Regula Falsi method failed to converge to desired tolerance."]];*)
	Return[temp]
];


IllinoisMethod[fFunction_, Interval_, NMAX_, fTol_, xTol_, parametrizationVariable_, ReqPrecision_:2*$MinPrecision] := Block[
			{f, Intervalo=Interval, newPoint, n, temp}, 
			(*Blocked local variables*)
	
	f[x_]:=fFunction/.parametrizationVariable->x;
	
	temp=InternalScaledMethod[f[x], Intervalo, NMAX, fTol, xTol, x, 1/2, ReqPrecision];
	(*If[temp[[1]]==NMAX+1, Print["Illinois method failed to converge to desired tolerance."]];*)
	Return[temp]
];


PegasusMethod[fFunction_, Interval_, NMAX_, fTol_, xTol_, parametrizationVariable_, ReqPrecision_:2*$MinPrecision] := Block[
			{f, Intervalo=Interval, newPoint, n, temp}, 
			(*Blocked local variables*)
	
	f[x_]:=fFunction/.parametrizationVariable->x;
	
	temp=InternalScaledMethod[f[x], Intervalo, NMAX, fTol, xTol, x, -1, ReqPrecision];
	(*If[temp[[1]]==NMAX+1, Print["Pegasus method failed to converge to desired tolerance."]];*)
	Return[temp]
];


ABMethod[fFunction_, Interval_, NMAX_, fTol_, xTol_, parametrizationVariable_, ReqPrecision_:2*$MinPrecision] := Block[
			{f, Intervalo=Interval, newPoint, n, temp}, 
			(*Blocked local variables*)
	
	f[x_]:=fFunction/.parametrizationVariable->x;
	
	temp=InternalScaledMethod[f[x], Intervalo, NMAX, fTol, xTol, x, -2, ReqPrecision];
	(*If[temp[[1]]==NMAX+1, Print["Anderson and Bjorck method failed to converge to desired tolerance."]];*)
	Return[temp]
];


Ford4[fFunction_, Interval_, NMAX_, fTol_, xTol_, parametrizationVariable_, ReqPrecision_:2*$MinPrecision] := Block[
			{f, Intervalo=Interval, newPoint, n, temp}, 
			(*Blocked local variables*)
	
	f[x_]:=fFunction/.parametrizationVariable->x;
	
	temp=InternalScaledMethod[f[x], Intervalo, NMAX, fTol, xTol, x, -4, ReqPrecision];
	(*If[temp[[1]]==NMAX+1, Print["Ford's 4 method failed to converge to desired tolerance."]];*)
	Return[temp]
];


ABI01[fFunction_, Interval_, NMAX_, fTol_, xTol_, parametrizationVariable_, ReqPrecision_:2*$MinPrecision] := Block[
			{f, Intervalo=Interval, newPoint, n, temp}, 
			(*Blocked local variables*)
	
	f[x_]:=fFunction/.parametrizationVariable->x;
	
	temp=InternalScaledMethod[f[x], Intervalo, NMAX, fTol, xTol, x, -0.1, ReqPrecision];
	(*If[temp[[1]]==NMAX+1, Print["Improved Anderson and Bjorck with \[Gamma]=0.1 method failed to converge to desired tolerance."]];*)
	Return[temp]
];


End[];


EndPackage[];
