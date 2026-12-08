all:	de/LC_MESSAGES/pandas.mo

pandas.po.de:			pandas.pot
	mv pandas.po.de pandas.po.de.bak
	msgmerge pandas.po.de.bak pandas.pot -o $@

de/LC_MESSAGES/pandas.mo:	pandas.po.de
	msgfmt pandas.po.de -o $@
