// Ghidra headless script. Run on a disposable copy of an ELF-derived Program.
// @category Analysis

import java.io.BufferedWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.HexFormat;
import java.util.Iterator;
import java.util.List;
import java.util.TreeSet;

import ghidra.app.cmd.disassemble.DisassembleCommand;
import ghidra.app.decompiler.DecompInterface;
import ghidra.app.decompiler.DecompileOptions;
import ghidra.app.decompiler.DecompileResults;
import ghidra.app.script.GhidraScript;
import ghidra.program.model.address.Address;
import ghidra.program.model.address.AddressSet;
import ghidra.program.model.listing.Function;
import ghidra.program.model.listing.FunctionManager;
import ghidra.program.model.listing.Instruction;
import ghidra.program.model.listing.Listing;
import ghidra.program.model.mem.MemoryBlock;
import ghidra.program.model.pcode.PcodeOpAST;
import ghidra.program.model.symbol.SourceType;

public class RecoverCold extends GhidraScript {
    private final class Candidate {
        final String addressText;
        final int size;
        final String name;
        final String expectedDigest;
        final Address start;
        final Address stop;
        final AddressSet extent;
        final List<String> previousOwners = new ArrayList<>();
        String digest = "";
        String disposition = "";
        int instructions;
        Function function;

        Candidate(String row) {
            String[] fields = row.split("\t", -1);
            addressText = fields[0];
            size = Integer.parseInt(fields[1]);
            name = fields[2];
            expectedDigest = fields[3];
            start = toAddr(Long.parseUnsignedLong(addressText.substring(2), 16));
            stop = start.add(size - 1L);
            extent = new AddressSet(start, stop);
        }

        void prepare() throws Exception {
            MemoryBlock block = currentProgram.getMemory().getBlock(start);
            if (block == null || !block.isExecute() || !block.contains(stop)) {
                throw new IllegalArgumentException("Symbol is not wholly in one executable block");
            }
            byte[] memory = new byte[size];
            if (currentProgram.getMemory().getBytes(start, memory) != size) {
                throw new IllegalArgumentException("Incomplete memory read");
            }
            digest = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(memory));
            if (!digest.equals(expectedDigest)) {
                throw new IllegalArgumentException("Loaded memory disagrees with independent ELF file slice");
            }
            Listing listing = currentProgram.getListing();
            for (Address cursor = start; cursor.compareTo(stop) <= 0; ) {
                Instruction instruction = listing.getInstructionAt(cursor);
                if (instruction == null) {
                    DisassembleCommand command = new DisassembleCommand(cursor, extent, false);
                    command.enableCodeAnalysis(false);
                    command.applyTo(currentProgram, monitor);
                    instruction = listing.getInstructionAt(cursor);
                }
                if (instruction == null || instruction.getMaxAddress().compareTo(stop) > 0) {
                    throw new IllegalArgumentException("No exact in-bounds instruction at " + cursor);
                }
                instructions++;
                cursor = instruction.getMaxAddress().add(1);
            }

            FunctionManager manager = currentProgram.getFunctionManager();
            List<Function> overlaps = new ArrayList<>();
            manager.getFunctionsOverlapping(extent).forEachRemaining(overlaps::add);
            for (Function owner : overlaps) {
                previousOwners.add(owner.getEntryPoint().toString());
                if (owner.getEntryPoint().equals(start) && owner.getBody().hasSameAddresses(extent)) {
                    function = owner;
                    continue;
                }
                // Any detached body belongs to this disposable Program database only.
                AddressSet remaining = new AddressSet(owner.getBody());
                remaining.delete(extent);
                if (!remaining.contains(owner.getEntryPoint())) {
                    manager.removeFunction(owner.getEntryPoint());
                } else {
                    owner.setBody(remaining);
                }
            }
            if (function == null) {
                function = manager.createFunction(name, start, extent, SourceType.IMPORTED);
            }
            if (function == null || !function.getBody().hasSameAddresses(extent)
                    || !function.getEntryPoint().equals(start)) {
                throw new IllegalArgumentException("Reconstructed function span does not match ELF symbol");
            }
        }

        void recover(DecompInterface provider, Path out, BufferedWriter evidence) throws Exception {
            String status = "unresolved";
            String file = "";
            TreeSet<String> outside = new TreeSet<>();
            if (function != null && disposition.isEmpty()) {
                DecompileResults result = provider.decompileFunction(function, 25, monitor);
                if (!result.decompileCompleted() || result.getDecompiledFunction() == null
                        || result.getHighFunction() == null) {
                    disposition = result.getErrorMessage();
                    if (disposition == null || disposition.isBlank()) {
                        disposition = "Decompiler did not emit C for the exact entry";
                    }
                } else {
                    for (Iterator<PcodeOpAST> ops = result.getHighFunction().getPcodeOps(); ops.hasNext(); ) {
                        Address pc = ops.next().getSeqnum().getTarget();
                        if (!extent.contains(pc)) {
                            outside.add(pc.toString());
                        }
                    }
                    String body = result.getDecompiledFunction().getC();
                    if (body == null || body.isBlank() || body.contains("halt_baddata")
                            || body.contains("Bad instruction") || body.contains("No pcode")) {
                        disposition = "Empty or invalid-instruction marker in decompiled body";
                    } else if (!outside.isEmpty()) {
                        disposition = "Lifted operations extend outside ELF cold symbol";
                    } else if (!result.getHighFunction().getFunction().getEntryPoint().equals(start)) {
                        disposition = "Decompiler returned a different entry";
                    } else {
                        status = "pseudocode";
                        file = addressText + ".c";
                        String notes = "// Ghidra 12.2; exact ELF cold fragment, with hot-entry register context\n"
                            + "// Fragment: " + name + "; extent: " + addressText + " through 0x" + stop
                            + " (inclusive)\n// Fragment bytes SHA-256: " + digest
                            + "\n// Any free registers or flag assumptions must be interpreted at the caller.\n";
                        Files.writeString(out.resolve(file), notes + body, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
                        disposition = "Standalone view of a cold partition. Hot-entry ABI is not inferred.";
                    }
                }
            }
            String detail = disposition.replace('\t', ' ').replace('\n', ' ').replace('\r', ' ');
            evidence.write(String.join("\t", addressText, Integer.toString(size), name, digest,
                String.join(",", previousOwners), Integer.toString(instructions), status, file,
                String.join(",", outside), detail));
            evidence.newLine();
            evidence.flush();
        }
    }

    @Override
    public void run() throws Exception {
        String[] args = getScriptArgs();
        Path manifest = Path.of(args[0]);
        Path out = Path.of(args[1]);
        String expectedElf = args[2];
        if (!expectedElf.equalsIgnoreCase(currentProgram.getExecutableSHA256())) {
            throw new IllegalArgumentException("Original Program digest mismatch: " + currentProgram.getExecutableSHA256());
        }
        List<Candidate> candidates = new ArrayList<>();
        for (String row : Files.readAllLines(manifest, StandardCharsets.UTF_8)) {
            Candidate candidate = new Candidate(row);
            candidates.add(candidate);
            try {
                candidate.prepare();
            } catch (Exception error) {
                candidate.disposition = error.toString();
            }
        }

        DecompInterface provider = new DecompInterface();
        try (BufferedWriter evidence = Files.newBufferedWriter(out.resolve("outcomes.tsv"),
                StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW)) {
            evidence.write("address\tsize\tname\tbytes_sha256\tprevious_owners\tinstructions\tstatus\tfile\toutside_pcode\tdetail\n");
            DecompileOptions options = new DecompileOptions();
            options.setMaxPayloadMBytes(256);
            provider.setOptions(options);
            provider.toggleSyntaxTree(true);
            provider.toggleCCode(true);
            if (!provider.openProgram(currentProgram)) {
                throw new IllegalStateException("Ghidra decompiler failed to open private Program");
            }
            for (Candidate candidate : candidates) {
                monitor.checkCancelled();
                try {
                    candidate.recover(provider, out, evidence);
                } catch (Exception error) {
                    candidate.function = null;
                    candidate.disposition = error.toString();
                    candidate.recover(provider, out, evidence);
                }
            }
        } finally {
            provider.dispose();
        }
    }
}
