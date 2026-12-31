% Cite-order bibliography with linked titles and literal publication details.
ENTRY { display author title url howpublished } {} {}
FUNCTION {begin.bib}
{ "\begin{thebibliography}{99}\raggedright\setlength{\itemsep}{3pt}\rightskip=6pt plus 1fil" write$ newline$ }
FUNCTION {end.bib}
{ newline$ "\end{thebibliography}" write$ newline$ }
FUNCTION {misc}
{ newline$
  "\bibitem{" cite$ * "}" * write$ newline$
  display ", " * write$ newline$
  "\href{" url * "}{" * title * "}" * write$ title #-1 #1 substring$ "?" = { skip$ } { "," write$ } if$ newline$
  howpublished write$ newline$
}
FUNCTION {control} {}
FUNCTION {default.type} { misc }
READ
EXECUTE {begin.bib}
ITERATE {call.type$}
EXECUTE {end.bib}
