% Compact bibliography in citation order. Retain the collaboration bylines.
ENTRY { author title url howpublished } {} {}
FUNCTION {control} {}
FUNCTION {openlist}
{ "\begin{thebibliography}{99}" write$ newline$ }
FUNCTION {closelist}
{ "\end{thebibliography}" write$ newline$ }
FUNCTION {misc}
{ "\bibitem{" cite$ * "}" * write$ newline$
  author write$ ", " write$ newline$
  "\href{" url * "}{\emph{" * title * "}}, " * write$ newline$
  howpublished write$ newline$ }
FUNCTION {article} 
{ "\bibitem{" cite$ * "}" * write$ newline$
  author write$ ", " write$ newline$
  howpublished write$ newline$ }
FUNCTION {default.type} { misc }
READ
EXECUTE {openlist}
ITERATE {call.type$}
EXECUTE {closelist}
