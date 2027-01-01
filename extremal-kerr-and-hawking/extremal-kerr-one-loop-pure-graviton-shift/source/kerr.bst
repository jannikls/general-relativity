ENTRY { author title howpublished } {} {}
FUNCTION {start} { "\begin{thebibliography}{99}" write$ newline$ }
FUNCTION {finish} { "\end{thebibliography}" write$ newline$ }
FUNCTION {misc}
{ "\bibitem{" cite$ * "}" * write$ newline$
  author ", " * write$ newline$
  "\textit{" title * "}, " * write$ newline$
  howpublished write$ newline$ }
FUNCTION {control} {}
FUNCTION {default.type} { misc }
READ
EXECUTE {start}
ITERATE {call.type$}
EXECUTE {finish}
