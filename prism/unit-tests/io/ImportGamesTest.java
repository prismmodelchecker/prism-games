package io;

import static io.ImportTestUtils.importerForText;
import static io.ImportTestUtils.importerForTextFiles;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.File;
import java.nio.file.Files;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import explicit.SMG;
import prism.ModelType;
import prism.Prism;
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
		check(importerForTextFiles(dir, "tra", tra));
	}

	private void check(ExplicitModelImporter importer) throws PrismException
	{
		ImportTestUtils.check("explicit", importer, "<<1>>Pmax=? [ F x=1 ]", 0.5);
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
		checkFails("invalid number of players -2) at line 2 of", "# Transitions (SMG)\n3:-2 3 4\n" + TRANSITIONS);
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

	/** A transitions file with a header line giving the names of the players */
	private static String withPlayers(String players)
	{
		return "# Transitions (SMG)\n# Players:" + players + "\n3:2 3 4\n" + TRANSITIONS;
	}

	@Test
	public void testPlayerNames() throws PrismException
	{
		String f = "Pmax=? [ F x=1 ]";
		ImportTestUtils.check("explicit", importerForTextFiles(dir, "tra", withPlayers(" p1, p2")),
				"<<p1>>" + f, 0.5, "<<1>>" + f, 0.5, "<<p1,p2>>" + f, 0.5, "<<p2>>Pmin=? [ F x=1 ]", 0.5);
		// Spaces are optional
		ImportTestUtils.check("explicit", importerForTextFiles(dir, "tra", withPlayers("p1,p2")), "<<p1>>" + f, 0.5);
		// A player without a name is given as its number
		ImportTestUtils.check("explicit", importerForTextFiles(dir, "tra", withPlayers(" 1, p2")), "<<1>>" + f, 0.5, "<<1,p2>>" + f, 0.5);
		// Unknown names, including when there are none in the file
		assertTrue(ImportTestUtils.checkError("explicit", importerForTextFiles(dir, "tra", withPlayers(" p1, p2")), "<<p3>>" + f).getMessage().contains("Unknown player"));
		assertTrue(ImportTestUtils.checkError("explicit", importerForTextFiles(dir, "tra", HEADER + TRANSITIONS), "<<p1>>" + f).getMessage().contains("Unknown player"));
	}

	@Test
	public void testPlayerNamesErrors() throws PrismException
	{
		checkFails("number of player names is 1, not 2) at line 2 of", withPlayers(" p1"));
		checkFails("number of player names is 3, not 2) at line 2 of", withPlayers(" p1, p2, p3"));
		checkFails("duplicate player name \"p1\") at line 2 of", withPlayers(" p1, p1"));
		checkFails("invalid player name \"\"", withPlayers(""));
		checkFails("invalid player name \"\"", withPlayers(" p1,"));
		checkFails("invalid player name \"p 2\"", withPlayers(" p1, p 2"));
		// A number has to be that of the player
		checkFails("invalid player name \"1\"", withPlayers(" p1, 1"));
		// Keywords are not allowed, since they could not be used in properties
		checkFails("invalid player name \"max\"", withPlayers(" max, p2"));
		// Repeated line, with other comments before it
		checkFails("multiple lists of players) at line 4 of", "# Transitions (SMG)\n# Players: p1, p2\n# a comment\n# Players: p1, p2\n3:2 3 4\n" + TRANSITIONS);
	}

	@Test
	public void testPlayerNamesNotGame() throws PrismException
	{
		// If the model is not a game, this is just a comment
		String tra = "# Transitions (DTMC)\n# Players: Alice and Bob\n2 2\n0 1 1\n1 1 1\n";
		ImportTestUtils.check("explicit", importerForTextFiles(dir, "tra", tra), "P=? [ F x=1 ]", 1.0);
	}

	@Test
	public void testPlayerNamesCombinedFile() throws Exception
	{
		// Line numbers in errors are for the whole file
		String[] starts = { "", "# a comment\n" };
		for (int i = 0; i < starts.length; i++) {
			File file = new File(dir, "model.pexp");
			Files.writeString(file.toPath(), starts[i] + withPlayers(" p1, p2"));
			PrismExplicitImporter importer = new PrismExplicitImporter((ModelType) null);
			importer.addCombinedFile(file);
			ImportTestUtils.check("explicit", importer, "<<p1>>Pmax=? [ F x=1 ]", 0.5);
			Files.writeString(file.toPath(), starts[i] + withPlayers(" p1, p1"));
			importer = new PrismExplicitImporter((ModelType) null);
			importer.addCombinedFile(file);
			ImportTestUtils.checkFails("explicit", importer, "duplicate player name \"p1\") at line " + (i + 2) + " of");
		}
	}

	@Test
	public void testPlayerNamesRoundTrip() throws PrismException
	{
		// Properties are parsed for the original model, but checked on the one exported and imported
		String model = "smg\nplayer p1 [a] endplayer\nplayer p2 [b], [c] endplayer\n"
				+ "module m\nx:[0..3];\n[a] x=0 -> 0.5:(x'=1)+0.5:(x'=2);\n[b] x=1 -> (x'=3);\n[c] x=1 -> (x'=2);\n[a] x>1 -> true;\nendmodule\n";
		for (ModelExportFormat format : new ModelExportFormat[] { ModelExportFormat.EXPLICIT, ModelExportFormat.UMB }) {
			Prism prism = ImportTestUtils.createPrism("explicit");
			try {
				prism.setTestRoundTrip(format);
				prism.loadPRISMModel(prism.parseModelString(model));
				ImportTestUtils.check(prism, "<<p1>>Pmax=? [ F x=3 ]", 0.0);
				ImportTestUtils.check(prism, "<<p2>>Pmax=? [ F x=3 ]", 0.5);
			} finally {
				prism.closeDown(false);
			}
		}
	}

	@Test
	public void testPlayerNamesExport() throws Exception
	{
		// Names are exported as they were imported; there is no header line if there are none
		for (String players : new String[] { "# Players: p1, p2\n", "# Players: 1, p2\n", "" }) {
			Prism prism = ImportTestUtils.createPrism("explicit");
			try {
				String tra = "# Transitions (SMG)\n" + players + "3:2 3 4\n" + TRANSITIONS;
				prism.loadModelFromExplicitFiles(importerForTextFiles(dir, "tra", tra));
				prism.buildModel();
				File file = new File(dir, "out.tra");
				prism.exportBuiltModelTransitions(file, new ModelExportOptions(ModelExportFormat.EXPLICIT));
				// (States and labels are also exported, after the transitions)
				String out = Files.readString(file.toPath()).replace(System.lineSeparator(), "\n");
				assertTrue(out.startsWith(tra), out);
			} finally {
				prism.closeDown(false);
			}
		}
	}

	@Test
	public void testDeadlockOwner() throws Exception
	{
		// State 2 is a deadlock, with no owner specified, so is owned by the first player. The model can be exported and imported again.
		String tra = "# Transitions (SMG)\n3:2 2 3\n0:0 0 1 0.5 a\n0:0 0 2 0.5 a\n1:1 0 1 1 b\n";
		for (ModelExportFormat format : new ModelExportFormat[] { ModelExportFormat.EXPLICIT, ModelExportFormat.UMB }) {
			Prism prism = ImportTestUtils.createPrism("explicit");
			try {
				prism.loadModelFromExplicitFiles(importerForTextFiles(dir, "tra", tra));
				prism.buildModel();
				assertEquals(0, ((SMG) prism.getBuiltModelExplicit()).getPlayer(2));
				File file = new File(dir, "out." + format);
				prism.exportBuiltModel(file, new ModelExportOptions(format));
				if (format == ModelExportFormat.UMB) {
					check(new UMBImporter(file));
				} else {
					PrismExplicitImporter importer = new PrismExplicitImporter((ModelType) null);
					importer.addCombinedFile(file);
					check(importer);
				}
			} finally {
				prism.closeDown(false);
			}
		}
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
