% Cite-order bibliography with linked titles and literal publication details.
ENTRY { author title url howpublished } {} {}
FUNCTION {begin.bib}
{ "\begin{thebibliography}{99}\raggedright\fontsize{9.25}{10.6}\selectfont" write$ newline$ }
FUNCTION {end.bib}
{ newline$ "\end{thebibliography}" write$ newline$ }
FUNCTION {misc}
{ newline$
  "\bibitem{" cite$ * "}" * write$ newline$
  author ", " * write$ newline$
  "\href{" url * "}{" * title * "}," * write$ newline$
  howpublished write$ newline$
}
FUNCTION {control} {}
FUNCTION {default.type} { misc }
READ
EXECUTE {begin.bib}
ITERATE {call.type$}
EXECUTE {end.bib}
