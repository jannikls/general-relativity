ENTRY { title url author howpublished } {} {}
FUNCTION {start} { "\begin{thebibliography}{99}" write$ newline$ }
FUNCTION {finish} { "\end{thebibliography}" write$ newline$ }
FUNCTION {control} { }
FUNCTION {misc}
{ "\bibitem{" cite$ * "}" * write$ newline$
  author write$ ", " write$ newline$
  "\href{" url * "}{" * title * "}, " * write$ newline$
  howpublished "." * write$ newline$ }
READ
EXECUTE {start}
ITERATE {call.type$}
EXECUTE {finish}
