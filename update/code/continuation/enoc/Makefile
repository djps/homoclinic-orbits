SCRIPT = auto.mag
#
# AUTO-07p (replaces the AUTO-97 fcon / f77 build of the original).
# AUTO_DIR must point at an AUTO-07p installation; the run script compiles mag.f itself.
#
AUTO = $(AUTO_DIR)/bin/auto

run:
	$(AUTO) $(SCRIPT)

clean:
	$(AUTO_DIR)/cmds/@clean
	rm -f fort.* *.o *.exe *~ core
