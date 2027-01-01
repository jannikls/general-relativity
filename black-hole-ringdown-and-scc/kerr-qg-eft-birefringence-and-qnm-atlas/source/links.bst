ENTRY { note } {} {}
FUNCTION {start} { "\begin{thebibliography}{99}" write$ newline$ }
FUNCTION {misc} { "\bibitem{" write$ cite$ write$ "}" write$ newline$ note write$ newline$ }
FUNCTION {endbib} { "\end{thebibliography}" write$ newline$ }
FUNCTION {control} {}
FUNCTION {default.type} { misc }
READ
EXECUTE {start}
ITERATE {call.type$}
EXECUTE {endbib}
