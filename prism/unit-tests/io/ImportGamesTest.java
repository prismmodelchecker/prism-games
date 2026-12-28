package io;

import static io.ImportTestUtils.importerForText;
import static io.ImportTestUtils.importerForTextFiles;

import java.io.File;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import prism.PrismException;

/**
 * Checks on the players of games when importing them.
 */
public class ImportGamesTest
{
	private static final String HEADER = "# Transitions (SMG)\n3:2 3 4\n";
	private static final String TRANSITIONS = "0:0 0 1 0.5 a\n0:0 0 2 0.5 a\n1:1 0 1 1 b\n2:0 0 2 1 a\n";

	@TempDir
	File dir;

	private void checkFails(String message, String tra) throws PrismException
	{
		ImportTestUtils.checkFails("explicit", importerForTextFiles(dir, "tra", tra), message);
	}

	private void check(String tra) throws PrismException
	{
		ImportTestUtils.check("explicit", importerForTextFiles(dir, "tra", tra), "<<1>>Pmax=? [ F x=1 ]", 0.5);
	}

	@Test
	public void testValid() throws PrismException
	{
		check(HEADER + TRANSITIONS);
		// Comments, blank lines and initial states
		check(HEADER + "- - 0 -\n# comment\n\n" + TRANSITIONS);
		// State 2 is a deadlock, so has no owner
		check("# Transitions (SMG)\n3:2 2 3\n0:0 0 1 0.5 a\n0:0 0 2 0.5 a\n1:1 0 1 1 b\n");
	}

	@Test
	public void testNumPlayers() throws PrismException
	{
		checkFails("number of players for the SMG is missing", "# Transitions (SMG)\n3 3 4\n" + TRANSITIONS);
		checkFails("number of players for the SMG is missing", "# Transitions (SMG)\n3:0 3 4\n" + TRANSITIONS);
		checkFails("For input string", "# Transitions (SMG)\n3: 3 4\n" + TRANSITIONS);
		checkFails("invalid number of players -2) at line 1 of", "# Transitions (SMG)\n3:-2 3 4\n" + TRANSITIONS);
		checkFails("invalid number of states/players 3:2:1", "# Transitions (SMG)\n3:2:1 3 4\n" + TRANSITIONS);
	}

	@Test
	public void testOwners() throws PrismException
	{
		String end = "1:1 0 1 1 b\n2:0 0 2 1 a\n";
		checkFails("player index 2 is too large for 2 players) at line 3 of", HEADER + "0:2 0 1 0.5 a\n0:2 0 2 0.5 a\n" + end);
		checkFails("player index -1 is invalid) at line 3 of", HEADER + "0:-1 0 1 0.5 a\n0:-1 0 2 0.5 a\n" + end);
		checkFails("state 0 has two different owners, 0 and 1) at line 4 of", HEADER + "0:0 0 1 0.5 a\n0:1 0 2 0.5 a\n" + end);
		checkFails("state owner missing or invalid) at line 4 of", HEADER + "0:0 0 1 0.5 a\n0 0 2 0.5 a\n" + end);
		checkFails("state owner missing or invalid) at line 3 of", HEADER + "0:0:0 0 1 0.5 a\n0:0 0 2 0.5 a\n" + end);
	}

	@Test
	public void testTransitions() throws PrismException
	{
		// Checks on transitions are as for MDPs
		checkFails("sum to 0.9", HEADER + "0:0 0 1 0.5 a\n0:0 0 2 0.4 a\n1:1 0 1 1 b\n2:0 0 2 1 a\n");
		checkFails("is negative", HEADER + "0:0 0 1 -0.5 a\n0:0 0 2 1.5 a\n1:1 0 1 1 b\n2:0 0 2 1 a\n");
		checkFails("state index 3 is too large", HEADER + "0:0 0 1 0.5 a\n0:0 0 3 0.5 a\n1:1 0 1 1 b\n2:0 0 2 1 a\n");
	}

	private void checkRewards(double expected, String tra, String trew) throws PrismException
	{
		ImportTestUtils.check("explicit", importerForText(dir, tra, trew), "<<1>>R{1}max=? [ Fc x=1 ]", expected);
	}

	@Test
	public void testTransitionRewards() throws PrismException
	{
		// Checking which rewards depend on the successor needs the transitions file, which includes the players
		String tra = HEADER + TRANSITIONS;
		String end = "1:1 0 1 1 b\n2:0 0 2 1 a\n";
		checkRewards(10, tra, "3 3 2\n0 0 1 10\n0 0 2 10\n");
		// Choices not in order
		checkRewards(10, HEADER + "1:1 0 1 1 b\n0:0 0 1 0.5 a\n0:0 0 2 0.5 a\n2:0 0 2 1 a\n", "3 3 2\n0 0 1 10\n0 0 2 10\n");
		// A row for a transition with probability zero, which is omitted from the model
		checkRewards(10, "# Transitions (SMG)\n3:2 3 5\n0:0 0 0 0 a\n0:0 0 1 0.5 a\n0:0 0 2 0.5 a\n" + end, "3 3 3\n0 0 0 7\n0 0 1 10\n0 0 2 10\n");
		// State-action-state rewards: a missing row, or different values
		checkRewards(5, tra, "3 3 1\n0 0 1 10\n");
		checkRewards(6, tra, "3 3 2\n0 0 1 10\n0 0 2 2\n");
	}
}
